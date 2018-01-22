module obsbias_tcv_covariance_mod
use iso_c_binding
use tovscv_bgc_mod
use obsbias_tcvllists, only :  obsbias_tcv_covariance_list,get_obsbias_tcv_covariance,get_obsbias_tcv_increment
use yomlun , only :  nulout

implicit none
private

contains
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_covariance_setup_c(c_self, c_conf) &
         & bind(c,name='obsbias_tcv_covariance_setup_f90')
use config_mod, only : config_get_string
use yomvar,only : ltovscv
implicit none
integer(kind=c_int), intent(inout)    :: c_self
type(c_ptr), intent(in)    :: c_conf
type(tovscv_bgc) :: template
type(tovscv_bgc), pointer :: self
character(len=64) :: clfname

call obsbias_tcv_covariance_list%add(c_self,template)
self=>get_obsbias_tcv_covariance(c_self)

call self%create_tovscv_bgc

end subroutine obsbias_tcv_covariance_setup_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_covariance_delete_c(c_self) bind(c,name='obsbias_tcv_covariance_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(tovscv_bgc), pointer :: self

self=>get_obsbias_tcv_covariance(c_self)
if(associated(self)) call self%deallocate_tovscv_bgc
call obsbias_tcv_covariance_list%remove(c_self)
c_self = 0

end subroutine obsbias_tcv_covariance_delete_c
! ------------------------------------------------------------------------------
subroutine obsbias_tcv_covariance_param_linearize_c(c_self) &
         & bind(c,name='obsbias_tcv_covariance_param_linearize_f90')
implicit none
integer(kind=c_int), intent(in)    :: c_self

type(tovscv_bgc), pointer :: self
self=>get_obsbias_tcv_covariance(c_self)


end subroutine obsbias_tcv_covariance_param_linearize_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_covariance_mult_c(c_self,c_dx1, c_dx2) &
         & bind(c,name='obsbias_tcv_covariance_mult_f90')
implicit none

integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dx1
integer(kind=c_int), intent(inout) :: c_dx2

type(tovscv_bgc), pointer :: self
type(tovscv), pointer :: dx1
type(tovscv), pointer :: dx2

self=>get_obsbias_tcv_covariance(c_self)
dx1=>get_obsbias_tcv_increment(c_dx1)
dx2=>get_obsbias_tcv_increment(c_dx2)
call self%mult_tovscv_bgc(dx1,dx2)

end subroutine obsbias_tcv_covariance_mult_c

! ------------------------------------------------------------------------------

subroutine obsbias_tcv_covariance_invmult_c(c_self,c_dx1, c_dx2) &
         & bind(c,name='obsbias_tcv_covariance_invmult_f90')

implicit none
integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dx1
integer(kind=c_int), intent(inout) :: c_dx2


type(tovscv_bgc), pointer :: self
type(tovscv), pointer :: dx1
type(tovscv), pointer :: dx2

self=>get_obsbias_tcv_covariance(c_self)
dx1=>get_obsbias_tcv_increment(c_dx1)
dx2=>get_obsbias_tcv_increment(c_dx2)
write(nulout,*) ' obsbias_tcv_covariance_invmult_c ',c_dx1,dx1%NVATOVLEN,dx1%NVATOVV,&
 & c_dx2,dx2%NVATOVLEN,dx2%NVATOVV

call self%invmult_tovscv_bgc(dx1,dx2)

end subroutine obsbias_tcv_covariance_invmult_c
! ------------------------------------------------------------------------------

subroutine obsbias_tcv_covariance_mult_sqrt_c(c_self,c_dv, c_dx) &
         & bind(c,name='obsbias_tcv_covariance_mult_sqrt_f90')
use varbc_ctlvec_mod
use obsbias_tcv_ctlvec_interface_mod
implicit none

integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dv
integer(kind=c_int), intent(inout) :: c_dx

type(tovscv_bgc), pointer  :: self
type(tovscv), pointer :: dv
type(tovscv), pointer  :: dx


self=>get_obsbias_tcv_covariance(c_self)
dv=>get_tcv_ctlvec(c_dv)
dx=>get_obsbias_tcv_increment(c_dx)

call self%mult_sqrt_tovscv_bgc(dv,dx)

end subroutine obsbias_tcv_covariance_mult_sqrt_c
! ------------------------------------------------------------------------------

subroutine obsbias_tcv_covariance_mult_sqrt_trans_c(c_self,c_dx, c_dv) &
         & bind(c,name='obsbias_tcv_covariance_mult_sqrt_trans_f90')
use varbc_ctlvec_mod
use obsbias_tcv_ctlvec_interface_mod
implicit none

integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dx
integer(kind=c_int), intent(inout) :: c_dv

type(tovscv_bgc), pointer  :: self
type(tovscv), pointer :: dx
type(tovscv), pointer :: dv

self=>get_obsbias_tcv_covariance(c_self)
dv=>get_tcv_ctlvec(c_dv)
dx=>get_obsbias_tcv_increment(c_dx)

call self%mult_sqrt_trans_tovscv_bgc(dx,dv)

end subroutine obsbias_tcv_covariance_mult_sqrt_trans_c
! ------------------------------------------------------------------------------
end module obsbias_tcv_covariance_mod
