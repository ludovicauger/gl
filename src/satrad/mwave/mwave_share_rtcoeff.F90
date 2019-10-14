subroutine mwave_share_rtcoeff (conv_rain, conv_snow, ksat)

! This is an access function to allow the mwave_screen IFS code to use
! a number of rain and snow conversion parameters owned by RTTOV.
!
! These module variables cannot be accessed directly in IFS because
! of the way the build is divided between IFS and SATRAD projects.
!
!     MWAVE_SHARE_RTCOEFF is called from MWAVE_SCREEN (ifs/mwave)
!
! History:
! Version   Date         Comment
! -------   ----         -------
!  1.0      06/03/2007   First implementation        (A. Geer)
!  2.0      24/09/2007   Copied for use with MWAVE   (P. Bauer)

! Imported Parameters:
!INTF_OFF
use rttov_const, only: rho_rain, rho_snow
use mwave_const, only: coef_rttov, coef_scatt

use yomhook , only : lhook, dr_hook
!INTF_ON
use parkind1, only : jprb, jpim

implicit none

real (kind=jprb),    intent (out), dimension (2) :: conv_rain, conv_snow
integer (kind=jpim), intent (in)                 :: ksat  ! Satellite index
!INTF_END

!* Local variables
real (kind=jprb) :: zhook_handle


if (lhook) call dr_hook ('MWAVE_SHARE_RTCOEFF',0,zhook_handle)

conv_rain (1) = coef_scatt(ksat) % conv_rain (1) * 3600.0_JPRB / rho_rain
conv_rain (2) = coef_scatt(ksat) % conv_rain (2)
conv_snow (1) = coef_scatt(ksat) % conv_sp   (1) * 3600.0_JPRB / rho_snow
conv_snow (2) = coef_scatt(ksat) % conv_sp   (2)

if (lhook) call dr_hook ('MWAVE_SHARE_RTCOEFF',1,zhook_handle)

end subroutine mwave_share_rtcoeff
