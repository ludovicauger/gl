subroutine raingg_screen (kstart, kend, kproma, klev, &   ! in    : dimensions        
                       & yd_raingg_phys, yd_raingg_rr)     ! in/out: 2d/3d fields


!**** Observation screening for 4D-Var with rain gauge observations

!     P. Lopez  ECMWF    August 2012

!     1. Pre-screening        

!     raingg_screen is called from CALLPAR (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
use parkind1, only: jpim, jprb
use yomhook , only: lhook, dr_hook

!* IFS
use yomraingg, only: raingg_phys_type, raingg_rr_type, raingg_no_obs, &
                   & raingg_obs_rr, raingg_snow, raingg_sea, &
                   & raingg_oro, raingg_fg_depar, raingg_active, &
                   & nacclx, kaccl 
use yomcst  , only: rtt
   
implicit none
         
!* Common variables
integer (kind=jpim), intent (in) :: kstart, kend, kproma, klev

type (raingg_phys_type), intent (inout) :: yd_raingg_phys (kproma)
type (raingg_rr_type)  , intent (inout) :: yd_raingg_rr   (kproma)

!* Local variables
integer (kind=jpim) :: i, iaccl

logical :: llfound_active, lltest(kproma)

! Adjustment variables
real (kind=jprb) :: zhook_handle
    
!* INTERFACES
#include "raingg_obsop.intfb.h"

if (lhook) call dr_hook ('RAINGG_SCREEN',0,zhook_handle)

! Loop over possible accumulation lengths
do iaccl = 1, nacclx

  !* Loop over active profiles
  do i = kstart, kend
  
    !* Skip grid points that are not related to an observation
    if ( btest( yd_raingg_rr (i) % screen (iaccl), raingg_no_obs ) ) cycle
  
    !* RR limits (in log[RR+repslog] space)
    if (yd_raingg_rr (i) % obs (iaccl) < 0.0_JPRB .or. yd_raingg_rr (i) % obs (iaccl) > 5.0_JPRB) &
      & yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_obs_rr)
  
    !* Check for sea points
    if (yd_raingg_phys (i) % lsm < 0.05_JPRB) &
      & yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_sea)
  
    !* Reject points where ground snowfall is likely to occur (T2m < +2 deg C)
    if (yd_raingg_phys (i) % t2m < (rtt + 2.0_jprb)) &
      & yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_snow)
  
    !* Reject points where standard deviation of filtered subgrid scale orography is > 100 m.
    if (yd_raingg_phys (i) % sdo > 100.0_jprb) &
      & yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_oro)
  
  enddo  ! i-loop

! Loop over possible accumulation lengths
enddo

! Look for active observations.
llfound_active = .false.
do iaccl = 1, nacclx
  lltest (kstart:kend) = btest(yd_raingg_rr (kstart:kend) % screen (iaccl), raingg_active)
  llfound_active = llfound_active .or. any(lltest(kstart:kend))
enddo

if (llfound_active) then

  !* Call forward operator
  call raingg_obsop (kstart, kend, kproma, klev, yd_raingg_phys, yd_raingg_rr)

  !* Check whether FG-departures are not too large
  do iaccl = 1, nacclx
    do i = kstart, kend
      if ( btest(yd_raingg_rr (i) % screen (iaccl), raingg_active) ) then    
        if (abs (yd_raingg_rr (i) % obs (iaccl) - yd_raingg_rr (i) % fw (iaccl)) > 1.5_jprb ) &
          &   yd_raingg_rr (i) % screen (iaccl) = ibset (yd_raingg_rr (i) % screen (iaccl), raingg_fg_depar)
      endif 
    enddo
  enddo

endif

if (lhook) call dr_hook ('RAINGG_SCREEN',1,zhook_handle)

end subroutine raingg_screen 
