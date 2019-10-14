module allobscovariance_interface_mod
!> Interfaces to be called from C++ for handling of obs error covariance
use iso_c_binding
use allobs_error_mod
use pm_linked_list_mod
implicit none
save

type(pm_linked_list) :: allobscovariance_list

private
public :: get_allobscovariance

contains

! ------------------------------------------------------------------------------

subroutine ifs_r_setup_c(c_self, c_odb, c_conf) bind(c,name='ifs_r_setup_f90')
use obs_space_mod
use odb_list_mod

implicit none
integer(kind=c_int),intent(inout) :: c_self
integer(kind=c_int),intent(in)    :: c_odb
type(c_ptr)        ,intent(in)    :: c_conf  !< Configuration

type(allobs_error) :: template
type(allobs_error), pointer :: self
type(obs_space), pointer :: odb

odb=>get_odb(c_odb)
call allobscovariance_list%add(c_self,template)
self=>get_allobscovariance(c_self)

call r_create(self, odb)

end subroutine ifs_r_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_r_delete_c(c_self) bind(c,name='ifs_r_delete_f90')
implicit none
integer(kind=c_int),intent(inout) :: c_self

type(allobs_error), pointer :: self

self=>get_allobscovariance(c_self)
call r_delete(self)
call allobscovariance_list%remove(c_self)
c_self = 0

end subroutine ifs_r_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_r_linearize_c(c_self, c_ovec) bind(c,name='ifs_r_linearize_f90')
use obsvec_mod 
use obsvec_interface_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_ovec

type(allobs_error), pointer :: self
type(type_obsvec), pointer :: ovec

self=>get_allobscovariance(c_self)
ovec=>get_obsvector(c_ovec)

call r_linearize(self, ovec)

end subroutine ifs_r_linearize_c

! ------------------------------------------------------------------------------

subroutine ifs_r_mult_c(c_self, c_dy1, c_dy2) bind(c,name='ifs_r_mult_f90')
use obsvec_mod 
use obsvec_interface_mod
implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dy1
integer(kind=c_int), intent(in) :: c_dy2

type(allobs_error), pointer :: self
type(type_obsvec),  pointer :: dy1
type(type_obsvec),  pointer :: dy2

self=>get_allobscovariance(c_self)
dy1=>get_obsvector(c_dy1)
dy2=>get_obsvector(c_dy2)

call r_mult(self, dy1, dy2)

end subroutine ifs_r_mult_c

! ------------------------------------------------------------------------------

subroutine ifs_r_imul_c(c_self, c_dy1, c_dy2) bind(c,name='ifs_r_imul_f90')
use obsvec_mod 
use obsvec_interface_mod

implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_dy1
integer(kind=c_int), intent(in) :: c_dy2

type(allobs_error), pointer :: self
type(type_obsvec),  pointer :: dy1
type(type_obsvec),  pointer :: dy2

self=>get_allobscovariance(c_self)
dy1=>get_obsvector(c_dy1)
dy2=>get_obsvector(c_dy2)

call r_invmult(self, dy1, dy2)

end subroutine ifs_r_imul_c

! ------------------------------------------------------------------------------

subroutine ifs_r_rmse_c(c_self, c_zz) bind(c,name='ifs_r_rmse_f90')
use parkind1, only: jprb
implicit none
integer(kind=c_int), intent(in)  :: c_self
real(c_double)     , intent(out) :: c_zz

type(allobs_error), pointer :: self
real(kind=jprb) :: zz

self=>get_allobscovariance(c_self)
zz = r_rmse(self)
c_zz = zz

end subroutine ifs_r_rmse_c

! ------------------------------------------------------------------------------

subroutine ifs_r_randomize_c(c_self, c_yy) bind(c,name='ifs_r_randomize_f90')
use obsvec_mod 
use obsvec_interface_mod

implicit none
integer(kind=c_int), intent(in) :: c_self
integer(kind=c_int), intent(in) :: c_yy

type(allobs_error), pointer :: self
type(type_obsvec), pointer :: yy

self=>get_allobscovariance(c_self)
yy=>get_obsvector(c_yy)

call r_randomize(self, yy)

end subroutine ifs_r_randomize_c

! ------------------------------------------------------------------------------
function  get_allobscovariance(c_self)
integer(kind=c_int), intent(in) :: c_self
type(allobs_error),pointer ::  get_allobscovariance
class(*),pointer :: this=>null()

call allobscovariance_list%get(c_self,this)
select type(self => this)
type is (allobs_error)
  get_allobscovariance=>self
class default
  call abor1('get_allobscovariance : unexpected type ')
end select

end function get_allobscovariance

! ------------------------------------------------------------------------------
end module allobscovariance_interface_mod
