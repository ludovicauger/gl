module obsbias_covariance_mod
use iso_c_binding
use error_covariance_param_mod
use varbc_class
use obsbiasllists, only :  obsbias_covariance_list,get_obsbias_covariance,get_obsbias_increment
!> Interfaces to be called from C++ for Fortran handling of param error
!covariances 
implicit none
private

contains
! ------------------------------------------------------------------------------
subroutine ifs_obs_bias_covariance_setup_c(c_self, c_conf) &
         & bind(c,name='ifs_obs_bias_covariance_setup_f90')
use fckit_configuration_module
use yomvar,only : lvarbc
implicit none
integer(kind=c_int), intent(inout)    :: c_self
type(c_ptr), intent(in)    :: c_conf
type(class_varbc) :: template
type(class_varbc), pointer :: self
integer(kind=c_int) :: kparam ! should be passed to obsbiasincrement?
character(len=:),allocatable  :: clfname
type(fckit_configuration) :: yconfig

yconfig = fckit_configuration(c_conf)

call obsbias_covariance_list%add(c_self,template)
self=>get_obsbias_covariance(c_self)

if(lvarbc) then
  if(.not.yconfig%get("filename",clfname)) call abor1('ifs_obs_bias_covariance_setup_c : filename missing')
  call self%setup_min(kparam,cdfilename=trim(clfname))
else
  self%nobparam=0
endif

end subroutine ifs_obs_bias_covariance_setup_c
! ------------------------------------------------------------------------------
subroutine ifs_obs_bias_covariance_delete_c(c_self) bind(c,name='ifs_obs_bias_covariance_delete_f90')
implicit none
integer(kind=c_int), intent(inout) :: c_self
type(class_varbc), pointer :: self

self=>get_obsbias_covariance(c_self)
if(associated(self).and.self%nobparam>0) call self%delete
call obsbias_covariance_list%remove(c_self)
c_self = 0

end subroutine ifs_obs_bias_covariance_delete_c
! ------------------------------------------------------------------------------
subroutine ifs_obs_bias_covariance_param_linearize_c(c_self) &
         & bind(c,name='ifs_obs_bias_covariance_param_linearize_f90')
implicit none
integer(kind=c_int), intent(in)    :: c_self

type(class_varbc), pointer :: self
self=>get_obsbias_covariance(c_self)


end subroutine ifs_obs_bias_covariance_param_linearize_c

! ------------------------------------------------------------------------------

subroutine ifs_obs_bias_covariance_mult_c(c_self,c_dx1, c_dx2) &
         & bind(c,name='ifs_obs_bias_covariance_mult_f90')
implicit none

integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dx1
integer(kind=c_int), intent(inout) :: c_dx2

type(class_varbc), pointer :: self
type(class_varbc), pointer :: dx1
type(class_varbc), pointer :: dx2

self=>get_obsbias_covariance(c_self)
dx1=>get_obsbias_increment(c_dx1)
dx2=>get_obsbias_increment(c_dx2)
if(dx1%nobparam > 0) call mult(self,dx1,dx2)

end subroutine ifs_obs_bias_covariance_mult_c

! ------------------------------------------------------------------------------

subroutine ifs_obs_bias_covariance_invmult_c(c_self,c_dx1, c_dx2) &
         & bind(c,name='ifs_obs_bias_covariance_invmult_f90')

implicit none
integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dx1
integer(kind=c_int), intent(inout) :: c_dx2


type(class_varbc), pointer :: self
type(class_varbc), pointer :: dx1
type(class_varbc), pointer :: dx2

self=>get_obsbias_covariance(c_self)
dx1=>get_obsbias_increment(c_dx1)
dx2=>get_obsbias_increment(c_dx2)

if(dx1%nobparam > 0) call invmult(self,dx1,dx2)

end subroutine ifs_obs_bias_covariance_invmult_c
! ------------------------------------------------------------------------------

subroutine ifs_obs_bias_covariance_mult_sqrt_c(c_self,c_dv, c_dx) &
         & bind(c,name='ifs_obs_bias_covariance_mult_sqrt_f90')
use varbc_ctlvec_mod
use obsbiasctlvec_interface_mod
implicit none

integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dv
integer(kind=c_int), intent(inout) :: c_dx

type(class_varbc), pointer  :: self
type(varbc_ctlvec), pointer :: dv
type(class_varbc), pointer  :: dx


self=>get_obsbias_covariance(c_self)
dv=>get_obsbiasctlvec(c_dv)
dx=>get_obsbias_increment(c_dx)

if(dx%nobparam > 0) call mult_sqrt_h(self,dv,dx)

end subroutine ifs_obs_bias_covariance_mult_sqrt_c
! ------------------------------------------------------------------------------

subroutine ifs_obs_bias_covariance_mult_sqrt_trans_c(c_self,c_dx, c_dv) &
         & bind(c,name='ifs_obs_bias_covariance_mult_sqrt_trans_f90')
use varbc_ctlvec_mod
use obsbiasctlvec_interface_mod
implicit none

integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dx
integer(kind=c_int), intent(inout) :: c_dv

type(class_varbc), pointer  :: self
type(class_varbc), pointer  :: dx
type(varbc_ctlvec), pointer :: dv

self=>get_obsbias_covariance(c_self)
dv=>get_obsbiasctlvec(c_dv)
dx=>get_obsbias_increment(c_dx)

if(dx%nobparam > 0) call mult_sqrt_h_trans(self,dx,dv)

end subroutine ifs_obs_bias_covariance_mult_sqrt_trans_c
! ------------------------------------------------------------------------------
subroutine ifs_obs_bias_covariance_param_randomize_c(c_self,c_dx) &
         & bind(c,name='ifs_obs_bias_covariance_param_randomize_f90')
use varbc_ctlvec_mod
use obsbiasctlvec_interface_mod
implicit none
 
integer(kind=c_int), intent(in)    :: c_self
integer(kind=c_int), intent(in)    :: c_dx
 
type(class_varbc), pointer  :: self
type(class_varbc), pointer  :: dx

self=>get_obsbias_covariance(c_self)
dx=>get_obsbias_increment(c_dx)

if(dx%nobparam > 0) call randomize(self,dx)

end subroutine ifs_obs_bias_covariance_param_randomize_c
! ------------------------------------------------------------------------------
end module obsbias_covariance_mod
