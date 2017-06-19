
!> Interfaces to be called from C++ for handling of obs error covariance

! ------------------------------------------------------------------------------

subroutine ifs_r_setup_c(c_self, c_odb, c_conf) bind(c,name='ifs_r_setup_f90')
use iso_c_binding
use allobs_error_mod
use obsvec_mod
use obs_space_mod

implicit none
type(c_ptr), intent(inout) :: c_self
type(c_ptr), intent(in)    :: c_odb
type(c_ptr), intent(in)    :: c_conf  !< Configuration

type(allobs_error), pointer :: self
type(obs_space), pointer :: odb

call c_f_pointer(c_odb, odb)

allocate(self)
call r_create(self, odb)
c_self = c_loc(self)

return
end subroutine ifs_r_setup_c

! ------------------------------------------------------------------------------

subroutine ifs_r_delete_c(c_self) bind(c,name='ifs_r_delete_f90')
use iso_c_binding
use allobs_error_mod

implicit none
type(c_ptr), intent(inout) :: c_self
type(allobs_error), pointer :: self

call c_f_pointer(c_self, self)
call r_delete(self)
write(0,*) 'WARNING - COMMENTED-OUT DEALLOCATE IN allobs_error_interface.F90'
!deallocate(self)
c_self = c_null_ptr

return
end subroutine ifs_r_delete_c

! ------------------------------------------------------------------------------

subroutine ifs_r_linearize_c(c_self, c_obs) bind(c,name='ifs_r_linearize_f90')
use iso_c_binding
use allobs_error_mod
use obsvec_mod 

implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_obs
type(allobs_error), pointer :: self
type(type_obsvec), pointer :: obs

call c_f_pointer(c_self, self)
call c_f_pointer(c_obs, obs)

call r_linearize(self, obs)

end subroutine ifs_r_linearize_c

! ------------------------------------------------------------------------------

subroutine ifs_r_mult_c(c_self, c_dy1, c_dy2) bind(c,name='ifs_r_mult_f90')
use iso_c_binding
use allobs_error_mod
use obsvec_mod 

implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(in)    :: c_dy1
type(c_ptr), intent(inout) :: c_dy2
type(allobs_error), pointer :: self
type(type_obsvec), pointer :: dy1
type(type_obsvec), pointer :: dy2

call c_f_pointer(c_self, self)
call c_f_pointer(c_dy1, dy1)
call c_f_pointer(c_dy2, dy2)

call r_mult(self, dy1, dy2)

end subroutine ifs_r_mult_c

! ------------------------------------------------------------------------------

subroutine ifs_r_imul_c(c_self, c_dy1, c_dy2) bind(c,name='ifs_r_imul_f90')
use iso_c_binding
use allobs_error_mod
use obsvec_mod 

implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(in)    :: c_dy1
type(c_ptr), intent(inout) :: c_dy2
type(allobs_error), pointer :: self
type(type_obsvec), pointer :: dy1
type(type_obsvec), pointer :: dy2

call c_f_pointer(c_self, self)
call c_f_pointer(c_dy1, dy1)
call c_f_pointer(c_dy2, dy2)

call r_invmult(self, dy1, dy2)

end subroutine ifs_r_imul_c

! ------------------------------------------------------------------------------

subroutine ifs_r_rmse_c(c_self, c_zz) bind(c,name='ifs_r_rmse_f90')
use iso_c_binding
use parkind1, only: jprb
use allobs_error_mod

implicit none
type(c_ptr), intent(in)     :: c_self
real(c_double), intent(out) :: c_zz
type(allobs_error), pointer :: self
real(kind=jprb) :: zz

call c_f_pointer(c_self, self)
zz = r_rmse(self)
c_zz = zz

end subroutine ifs_r_rmse_c

! ------------------------------------------------------------------------------

subroutine ifs_r_randomize_c(c_self, c_yy) bind(c,name='ifs_r_randomize_f90')
use iso_c_binding
use allobs_error_mod
use obsvec_mod 

implicit none
type(c_ptr), intent(in)    :: c_self
type(c_ptr), intent(inout) :: c_yy
type(allobs_error), pointer :: self
type(type_obsvec), pointer :: yy

call c_f_pointer(c_self, self)
call c_f_pointer(c_yy, yy)

call r_randomize(self, yy)

end subroutine ifs_r_randomize_c

! ------------------------------------------------------------------------------
