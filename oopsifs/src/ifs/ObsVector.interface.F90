module obsvec_interface_mod
use parkind1
use iso_c_binding
use obsvec_mod 
use pm_linked_list_mod
use odb_list_mod
implicit none
save

type(pm_linked_list) :: obsvector_list

private
public :: get_obsvector
contains
! ------------------------------------------------------------------------------

subroutine ifs_obsvec_setup_c(c_self, c_odb) bind(c,name='ifs_obsvec_setup_f90')
use obs_space_mod
implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in)    :: c_odb

type(type_obsvec), pointer :: self
type(type_obsvec) :: template
type(obs_space), pointer :: odb

call obsvector_list%add(c_self,template)
self=>get_obsvector(c_self)
odb=>get_odb(c_odb)

call allocate_obsvec(self, odb)

end subroutine ifs_obsvec_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_delete_c(c_self) bind(c,name='ifs_obsvec_delete_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
type(type_obsvec), pointer :: self

self=>get_obsvector(c_self)
call delete(self)
call obsvector_list%remove(c_self)
c_self=0

end subroutine ifs_obsvec_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_clone_c(c_self,c_other) bind(c,name='ifs_obsvec_clone_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in)    :: c_other
type(type_obsvec), pointer :: self, other
type(type_obsvec) :: template

call obsvector_list%add(c_self,template)
self=>get_obsvector(c_self)
other=>get_obsvector(c_other)
call clone(other,self)

end subroutine ifs_obsvec_clone_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_assign_c(c_self,c_other) bind(c,name='ifs_obsvec_assign_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in)   :: c_other
type(type_obsvec), pointer :: self, other

self=>get_obsvector(c_self)
other=>get_obsvector(c_other)
self = other

end subroutine ifs_obsvec_assign_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_zero_c(c_self) bind(c,name='ifs_obsvec_zero_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self

type(type_obsvec), pointer :: self

self=>get_obsvector(c_self)
call zeros(self)

end subroutine ifs_obsvec_zero_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_mul_scal_c(c_self,c_zz) bind(c,name='ifs_obsvec_mul_scal_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
real(c_double)     ,intent(in)    :: c_zz

type(type_obsvec), pointer :: self
real(kind=jprb) :: zz

self=>get_obsvector(c_self)
zz = c_zz
call mul_scal(self,zz)

end subroutine ifs_obsvec_mul_scal_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_add_c(c_self,c_other) bind(c,name='ifs_obsvec_add_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in)    :: c_other

type(type_obsvec), pointer :: self, other

self=>get_obsvector(c_self)
other=>get_obsvector(c_other)
call add(self,other)

end subroutine ifs_obsvec_add_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_sub_c(c_self,c_other) bind(c,name='ifs_obsvec_sub_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in)    :: c_other

type(type_obsvec), pointer :: self, other

self=>get_obsvector(c_self)
other=>get_obsvector(c_other)
call sub(self,other)

end subroutine ifs_obsvec_sub_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_mul_c(c_self,c_other) bind(c,name='ifs_obsvec_mul_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in)    :: c_other

type(type_obsvec), pointer :: self, other

self=>get_obsvector(c_self)
other=>get_obsvector(c_other)
call mul(self,other)

end subroutine ifs_obsvec_mul_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_div_c(c_self,c_other) bind(c,name='ifs_obsvec_div_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in)    :: c_other

type(type_obsvec), pointer :: self, other

self=>get_obsvector(c_self)
other=>get_obsvector(c_other)
call div(self,other)

end subroutine ifs_obsvec_div_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_axpy_c(c_self,c_other, c_zz) bind(c,name='ifs_obsvec_axpy_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in) :: c_other
real(c_double),intent(in)  :: c_zz

type(type_obsvec), pointer :: self, other
real(kind=jprb) :: zz

self=>get_obsvector(c_self)
other=>get_obsvector(c_other)
zz = c_zz

call axpy(self,other,zz)

end subroutine ifs_obsvec_axpy_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_dotprod_c(c_self,c_other, c_zz) bind(c,name='ifs_obsvec_dotprod_f90')
implicit none
integer(kind=c_int),intent(in) :: c_self
integer(kind=c_int),intent(in) :: c_other
real(c_double),intent(out)  :: c_zz

type(type_obsvec), pointer :: self, other
real(kind=jprb) :: zz

self=>get_obsvector(c_self)
other=>get_obsvector(c_other)
call dotprod(self,other,zz)
c_zz=zz

end subroutine ifs_obsvec_dotprod_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_random_c(c_self) bind(c,name='ifs_obsvec_random_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self

type(type_obsvec), pointer :: self

self=>get_obsvector(c_self)
call random(self)

end subroutine ifs_obsvec_random_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_invert_c(c_self) bind(c,name='ifs_obsvec_invert_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self

type(type_obsvec), pointer :: self

self=>get_obsvector(c_self)
call invert(self)

end subroutine ifs_obsvec_invert_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_read_c(c_odb, c_self, c_name, c_len) bind(c,name='ifs_obsvec_read_f90')
use obs_space_mod
use fckit_c_interop_module
implicit none
integer(kind=c_int),intent(in)    :: c_odb
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int), intent(in)   :: c_len
character(kind=c_char, len=1), dimension(c_len), intent(in) :: c_name

type(obs_space), pointer :: odb
type(type_obsvec), pointer :: self
character(len=:),allocatable    :: f_name

odb=>get_odb(c_odb)
self=>get_obsvector(c_self)
f_name=c_str_to_string(c_name)
call read_obsvec(self,odb,f_name)

end subroutine ifs_obsvec_read_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_write_c(c_odb, c_self, c_name, c_len) bind(c,name='ifs_obsvec_write_f90')
! write data to odb
use obs_space_mod
use fckit_c_interop_module
implicit none
integer(kind=c_int),intent(inout) :: c_odb
integer(kind=c_int),intent(in)    :: c_self
integer(kind=c_int),intent(in)    :: c_len
character(kind=c_char, len=1), dimension(c_len), intent(in) :: c_name

type(obs_space), pointer :: odb
type(type_obsvec), pointer :: self
character(len=:),allocatable    :: f_name

odb=>get_odb(c_odb)
self=>get_obsvector(c_self)
f_name=c_str_to_string(c_name)
call write_obsvec(self, odb, f_name)

end subroutine ifs_obsvec_write_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_minmaxavg_c(c_self, c_min, c_max, c_avg) bind(c,name='ifs_obsvec_minmaxavg_f90')
implicit none
integer(kind=c_int), intent(in)  :: c_self
real(c_double)     , intent(out) :: c_min, c_max, c_avg

type(type_obsvec), pointer :: self
real(kind=jprb) :: zmin, zmax, zavg

self=>get_obsvector(c_self)
call minmaxavg(self, zavg, zmin, zmax)
c_avg=zavg
c_min=zmin
c_max=zmax

end subroutine ifs_obsvec_minmaxavg_c

! ------------------------------------------------------------------------------

subroutine ifs_obsvec_nobs_c(c_self, c_nobs) bind(c,name='ifs_obsvec_nobs_f90')
implicit none
integer(kind=c_int), intent(in)  :: c_self
integer(c_int)     , intent(out) :: c_nobs

type(type_obsvec), pointer :: self
integer(kind=jpim) :: iobs

self=>get_obsvector(c_self)
call nobs(self, iobs)
c_nobs = iobs

end subroutine ifs_obsvec_nobs_c
! ------------------------------------------------------------------------------

function  get_obsvector(c_self)
integer(kind=c_int), intent(in) :: c_self
type(type_obsvec),pointer ::  get_obsvector
class(*),pointer :: this=>null()

call obsvector_list%get(c_self,this)
select type(self => this)
type is (type_obsvec)
  get_obsvector=>self
class default
  call abor1('get_obsvector : unexpected type ')
end select

end function get_obsvector
! ------------------------------------------------------------------------------
end module obsvec_interface_mod
