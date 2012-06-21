subroutine onedvar_rain_coeffs (rain_density, snow_density, conv_rain, conv_sp)

! This is an access function to allow the onedvar IFS code to use
! a number of rain and snow conversion parameters owned by RTTOV.
!
! These module variables cannot be accessed directly in IFS because
! of the way the build is divided between IFS and SATRAD projects.
!
! History:
! Version   Date         Comment
! -------   ----         -------
!  1.0      06/03/2007   First implementation (A. Geer)
!

! Imported Parameters:
use rttov_const  , Only: rho_rain, rho_snow
use onedvar_variables, only: coef_scatt

use yomhook   ,only : lhook,   dr_hook
use parkind1, Only : jprb

implicit none

real(kind=jprb), intent (out) :: rain_density, snow_density
real(kind=jprb), intent (out), dimension(2) :: conv_rain, conv_sp

real(kind=jprb)    :: zhook_handle

IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAIN_COEFFS',0,ZHOOK_HANDLE)

conv_rain = coef_scatt(1)%conv_rain
conv_sp = coef_scatt(1)%conv_sp
rain_density = rho_rain
snow_density = rho_snow

IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAIN_COEFFS',1,ZHOOK_HANDLE)

End Subroutine onedvar_rain_coeffs
