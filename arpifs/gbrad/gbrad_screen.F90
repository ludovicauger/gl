subroutine gbrad_screen (kstart, kend, kproma, klev, &   ! in    : dimensions        
                       & yd_gbrad_phys, yd_gbrad_rr)     ! in/out: 2d/3d fields


!**** Observation screening for 4D-Var with radar rain observations

!     P. Lopez  ECMWF    December 2008

!     1. Pre-screening        

!     gbrad_screen is called from CALLPAR (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yomgbrad, only: gbrad_phys_type, gbrad_rr_type, gbrad_no_obs, &
                  & gbrad_obs_rr, gbrad_snow, gbrad_sea, &
                  & gbrad_anaprop, gbrad_fg_depar, gbrad_active   
use yomcst  , only: rtt
   
implicit none
         
!* Common variables
integer (kind=jpim), intent (in)       :: kstart, kend, kproma, klev

type (gbrad_phys_type), intent (inout) :: yd_gbrad_phys (kproma)
type (gbrad_rr_type)  , intent (inout) :: yd_gbrad_rr   (kproma)

!* Local variables
integer (kind=jpim) :: i
real (kind=jprb)    :: zdndz_min(kproma)
real (kind=jprb)    :: zrefrac(kproma,klev)

! Adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "gbrad_obsop.intfb.h"
#include "gbrad_refrac.intfb.h"

if (lhook) call dr_hook ('GBRAD_SCREEN',0,zhook_handle)

!* Loop over active profiles
do i = kstart, kend

  !* Skip grid points that are not related to an observation
  if ( btest( yd_gbrad_rr (i) % screen, gbrad_no_obs ) ) cycle

  !* RR limits (in log[RR+repslog] space)
  if (yd_gbrad_rr (i) % obs < 0.0_JPRB .or. yd_gbrad_rr (i) % obs > 5.0_JPRB) &
    & yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_obs_rr)

  !* Check for sea points
  if (yd_gbrad_phys (i) % lsm < 0.5_JPRB) &
    & yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_sea)

  !* Reject points where ground snowfall is likely to occur (T2m < +1 deg C)
  if (yd_gbrad_phys (i) % t2m < (rtt + 1.0_jprb)) &
    & yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_snow)

enddo  ! i-loop

!* Refractivity check to identify anomalous propagation conditions.
!* Compute atmospheric refractivity profile and its minimum gradient
!  inside the lower troposphere.
call gbrad_refrac (kstart, kend, kproma, klev, &
                 & yd_gbrad_phys, zrefrac, zdndz_min)

do i = kstart, kend

  ! Reject ducting occurrence
  if (zdndz_min (i) <= -0.157_jprb) &
    & yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_anaprop)

  !* Set active flag    
!LLL  if (yd_gbrad_rr (i) % screen == 0) &
!LLL    & yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_active)

enddo  ! i-loop

if ( any( btest(yd_gbrad_rr (kstart:kend) % screen, gbrad_active) ) ) then

  !* Call forward operator
  call gbrad_obsop (kstart, kend, kproma, klev, yd_gbrad_phys, yd_gbrad_rr)

  !* Check whether FG-departures are not too large
  do i = kstart, kend
    if ( btest(yd_gbrad_rr (i) % screen, gbrad_active) ) then    
      if (abs (yd_gbrad_rr (i) % obs  - yd_gbrad_rr (i) % fw ) > 1.5_jprb ) &
        &   yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_fg_depar)
    endif 
  enddo

endif

if (lhook) call dr_hook ('GBRAD_SCREEN',1,zhook_handle)

end subroutine gbrad_screen 
