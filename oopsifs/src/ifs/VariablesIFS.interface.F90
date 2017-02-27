module vars_list_mod

use variables_mod

#define LISTED_TYPE variables

!> Linked list interface - defines registry_t type
#include "linkedList.intf.F90"

!> Global registry
type(registry_t) :: vars_list

private
public vars_list

! ------------------------------------------------------------------------------
contains
! ------------------------------------------------------------------------------

!> Linked list implementation
#include "linkedList.F90"

! ------------------------------------------------------------------------------

!> Interfaces to be called from C++ for Fortran handling of IFS variables

! ------------------------------------------------------------------------------

subroutine ifs_variables_create_c(c_self, c_conf) bind(c,name='ifs_variables_create_f90')
use iso_c_binding
use config_mod
use field_definitions, only : fid
use parkind1, only : jpim
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_conf

class(variables), pointer :: self
integer(kind=jpim) :: ivar, ids(6)

ivar = config_get_int(c_conf, "variables")
if (ivar<0 .or. ivar>3) call abor1_ftn("ifs_variables_create: variables invalid")

call vars_list%add(c_self)
call vars_list%get(c_self, self)

if (ivar > 0) then
  ids(:)=(/fid%u, fid%v, fid%t, fid%q, fid%o3, fid%sp /)
  call variables_create(self, ids)
else
  call variables_create(self, .false.)
endif

end subroutine ifs_variables_create_c

! ------------------------------------------------------------------------------

subroutine ifs_variables_setup_c(c_self, c_ctl, c_lin) bind(c,name='ifs_variables_setup_f90')
use iso_c_binding
use field_definitions, only : fid
use variables_mod
use parkind1, only : jpim
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in) :: c_ctl
integer(kind=c_int), intent(in) :: c_lin
class(variables), pointer :: self
logical :: llinc, llctl
integer(kind=jpim) :: ids(6)

llinc = (c_lin/=0)
llctl = (c_ctl/=0)

call vars_list%add(c_self)
call vars_list%get(c_self, self)

if (llctl) then
  ids(:)=(/fid%u, fid%v, fid%t, fid%q, fid%o3, fid%sp /)
  call variables_create(self, ids)
else
  call variables_create(self, llctl, llinc)
endif

end subroutine ifs_variables_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_variables_clone_c(c_self, c_rhs) bind(c,name='ifs_variables_clone_f90')
use iso_c_binding
implicit none
integer(kind=c_int), intent(inout) :: c_self
integer(kind=c_int), intent(in)    :: c_rhs
class(variables), pointer :: self
class(variables), pointer :: rhs

call vars_list%add(c_self)
call vars_list%get(c_self, self)
call vars_list%get(c_rhs, rhs)

call variables_clone(self,rhs)

end subroutine ifs_variables_clone_c

! ------------------------------------------------------------------------------

subroutine ifs_variables_delete_c(c_self) bind(c,name='ifs_variables_delete_f90')
use iso_c_binding
implicit none
integer(kind=c_int), intent(inout) :: c_self
class(variables), pointer :: self

call vars_list%get(c_self, self)
CALL variables_delete(self)
call vars_list%remove(c_self)

end subroutine ifs_variables_delete_c

! ------------------------------------------------------------------------------

end module vars_list_mod
