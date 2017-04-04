!> Interfaces to be called from C++ for Fortran handling of param error
!covariances 

! ------------------------------------------------------------------------------
subroutine ifs_error_covariance_param_linearize_c(c_self) &
         & bind(c,name='ifs_error_covariance_param_linearize_f90')
use iso_c_binding
use error_covariance_param_mod
use varbc_class
implicit none
type(c_ptr), intent(in)    :: c_self

type(class_varbc), pointer :: self
call c_f_pointer(c_self,self)

end subroutine ifs_error_covariance_param_linearize_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_param_mult_c(c_dx1, c_dx2) &
         & bind(c,name='ifs_error_covariance_param_mult_f90')
use iso_c_binding
use error_covariance_param_mod
use varbc_class

implicit none

type(c_ptr), intent(in)    :: c_dx1
type(c_ptr), intent(inout) :: c_dx2

type(class_varbc), pointer :: dx1
type(class_varbc), pointer :: dx2

call c_f_pointer(c_dx1,dx1)
call c_f_pointer(c_dx2,dx2)

call mult(dx1,dx2)

c_dx2 = c_loc(dx2) 
end subroutine ifs_error_covariance_param_mult_c

! ------------------------------------------------------------------------------

subroutine ifs_error_covariance_param_invmult_c(c_dx1, c_dx2) &
         & bind(c,name='ifs_error_covariance_param_invmult_f90')
use iso_c_binding
use error_covariance_param_mod
use varbc_class

implicit none
type(c_ptr), intent(in) :: c_dx1
type(c_ptr), intent(inout) :: c_dx2

type(class_varbc), pointer :: dx1
type(class_varbc), pointer :: dx2

call c_f_pointer(c_dx1,dx1)
call c_f_pointer(c_dx2,dx2)

call invmult(dx1,dx2)

c_dx2 = c_loc(dx2) 

end subroutine ifs_error_covariance_param_invmult_c
