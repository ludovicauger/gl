module vars_list_mod

use variables_mod
use iso_c_binding
use pm_linked_list_mod
implicit none
save

type(pm_linked_list) :: vars_list

private
public :: get_vars

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

!> Interfaces to be called from C++ for Fortran handling of IFS variables

! ------------------------------------------------------------------------------

subroutine ifs_variables_create_c(c_self, c_conf) bind(c,name='ifs_variables_create_f90')
use fckit_configuration_module
use field_definitions, only : fid
use yomct0, only : lecmwf
use parkind1, only : jpim
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf

class(variables), pointer :: self
type(variables) :: template
integer(kind=jpim) :: ivar
integer(kind=jpim), allocatable :: ids(:)
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)

if(.not.yconfig%get("variables",ivar)) call abor1('ifs_variables_create: variables misssing from config ')
if (ivar<0 .or. ivar>3) call abor1_ftn("ifs_variables_create: variables invalid")

call vars_list%add(c_self,template)
self=>get_vars(c_self)
if (ivar > 0) then
  if (lecmwf) then
    allocate(ids(6))
    ids(:)=(/fid%u, fid%v, fid%t, fid%q, fid%o3, fid%sp /)
  else
    if ( ivar == 1 ) then
      allocate(ids(5))
      ids(:)=(/fid%u, fid%v, fid%t, fid%q, fid%sp /)
    else if ( ivar == 2 ) then
      allocate(ids(2))
      ids(:)=(/fid%u, fid%v/)
    else if ( ivar == 3 ) then
      allocate(ids(10))
      ids(:)=(/fid%u, fid%v, fid%t, fid%q, fid%sp, fid%l, fid%r, fid%i, fid%s, fid%g /)
    endif
  endif
  call variables_create(self, ids)
else
  call variables_create(self, .false.)
endif

end subroutine ifs_variables_create_c

! ------------------------------------------------------------------------------

subroutine ifs_variables_setup_c(c_self, c_ctl, c_lin) bind(c,name='ifs_variables_setup_f90')
use field_definitions, only : fid
use parkind1, only : jpim
use yomct0, only : lecmwf
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in) :: c_ctl
integer(kind=c_int), intent(in) :: c_lin
class(variables), pointer :: self
type(variables) :: template
logical :: llinc, llctl
integer(kind=jpim), allocatable :: ids(:)

llinc = (c_lin/=0)
llctl = (c_ctl/=0)

call vars_list%add(c_self,template)
self=>get_vars(c_self)

if (llctl) then
  if (lecmwf) then
    allocate(ids(6))
    ids(:)=(/fid%u, fid%v, fid%t, fid%q, fid%o3, fid%sp /)
  else
    allocate(ids(5))
    ids(:)=(/fid%u, fid%v, fid%t, fid%q, fid%sp /)
  endif

  call variables_create(self, ids)
else
  call variables_create(self, llctl, llinc)
endif

end subroutine ifs_variables_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_variables_clone_c(c_self, c_rhs) bind(c,name='ifs_variables_clone_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_rhs
type(variables) :: template
class(variables), pointer :: self
class(variables), pointer :: rhs

call vars_list%add(c_self,template)
self=>get_vars(c_self)
rhs=>get_vars(c_rhs)

call variables_clone(self,rhs)

end subroutine ifs_variables_clone_c

! ------------------------------------------------------------------------------

subroutine ifs_variables_delete_c(c_self) bind(c,name='ifs_variables_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
class(variables), pointer :: self

self=>get_vars(c_self)
call variables_delete(self)
call vars_list%remove(c_self)

end subroutine ifs_variables_delete_c

! ------------------------------------------------------------------------------

function  get_vars(c_self)
integer(kind=c_int), intent(in) :: c_self
type(variables),pointer ::  get_vars
class(*),pointer :: this=>null()

call vars_list%get(c_self,this)
select type(self => this)
type is (variables)
  get_vars=>self
class default
  call abor1('get_vars : unexpected type ')
end select

end function get_vars

! ------------------------------------------------------------------------------

end module vars_list_mod
