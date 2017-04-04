SUBROUTINE GBRAD_SCREEN (YDEPHY,KSTART, KEND, KPROMA, KLEV,&! in    : dimensions        
                       & YD_GBRAD_PHYS, YD_GBRAD_RR)     ! in/out: 2d/3d fields


!**** Observation screening for 4D-Var with radar rain observations

!     P. Lopez  ECMWF    December 2008

!     1. Pre-screening        

!     gbrad_screen is called from CALLPAR (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
USE YOEPHY , ONLY : TEPHY
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMGBRAD, ONLY: GBRAD_PHYS_TYPE, GBRAD_RR_TYPE, GBRAD_NO_OBS, &
                  & GBRAD_OBS_RR, GBRAD_SNOW, GBRAD_SEA, &
                  & GBRAD_ANAPROP, GBRAD_FG_DEPAR, GBRAD_ACTIVE   
USE YOMCST  , ONLY: RTT
   
IMPLICIT NONE
         
!* Common variables
TYPE(TEPHY)         ,INTENT(INOUT)     :: YDEPHY
INTEGER (KIND=JPIM), INTENT (IN)       :: KSTART, KEND, KPROMA, KLEV

TYPE (GBRAD_PHYS_TYPE), INTENT (INOUT) :: YD_GBRAD_PHYS (KPROMA)
TYPE (GBRAD_RR_TYPE)  , INTENT (INOUT) :: YD_GBRAD_RR   (KPROMA)

!* Local variables
INTEGER (KIND=JPIM) :: I
REAL (KIND=JPRB)    :: ZDNDZ_MIN(KPROMA)
REAL (KIND=JPRB)    :: ZREFRAC(KPROMA,KLEV)

! Adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "gbrad_obsop.intfb.h"
#include "gbrad_refrac.intfb.h"

IF (LHOOK) CALL DR_HOOK ('GBRAD_SCREEN',0,ZHOOK_HANDLE)

!* Loop over active profiles
DO I = KSTART, KEND

  !* Skip grid points that are not related to an observation
  IF ( BTEST( YD_GBRAD_RR (I) % SCREEN, GBRAD_NO_OBS ) ) CYCLE

  !* RR limits (in log[RR+repslog] space)
  IF (YD_GBRAD_RR (I) % OBS < 0.0_JPRB .OR. YD_GBRAD_RR (I) % OBS > 5.0_JPRB)&
    & YD_GBRAD_RR (I) % SCREEN = IBSET (YD_GBRAD_RR (I) % SCREEN, GBRAD_OBS_RR)

  !* Check for sea points
  IF (YD_GBRAD_PHYS (I) % LSM < 0.5_JPRB)&
    & YD_GBRAD_RR (I) % SCREEN = IBSET (YD_GBRAD_RR (I) % SCREEN, GBRAD_SEA)

  !* Identify points where ground snowfall is likely to occur (T2m < +1 deg C)
  IF (YD_GBRAD_PHYS (I) % T2M < (RTT + 1.0_JPRB))&
    & YD_GBRAD_RR (I) % SCREEN = IBSET (YD_GBRAD_RR (I) % SCREEN, GBRAD_SNOW)

ENDDO  ! i-loop

!* Refractivity check to identify anomalous propagation conditions.
!* Compute atmospheric refractivity profile and its minimum gradient
!  inside the lower troposphere.
CALL GBRAD_REFRAC (KSTART, KEND, KPROMA, KLEV,&
                 & YD_GBRAD_PHYS, ZREFRAC, ZDNDZ_MIN)

DO I = KSTART, KEND

  ! Reject ducting occurrence
  IF (ZDNDZ_MIN (I) <= -0.157_JPRB)&
    & YD_GBRAD_RR (I) % SCREEN = IBSET (YD_GBRAD_RR (I) % SCREEN, GBRAD_ANAPROP)

  !* Set active flag    
!LLL  if (yd_gbrad_rr (i) % screen == 0) &
!LLL    & yd_gbrad_rr (i) % screen = ibset (yd_gbrad_rr (i) % screen, gbrad_active)

ENDDO  ! i-loop

IF ( ANY( BTEST(YD_GBRAD_RR (KSTART:KEND) % SCREEN, GBRAD_ACTIVE) ) ) THEN

  !* Call forward operator
  CALL GBRAD_OBSOP(YDEPHY,KSTART,KEND,KPROMA,KLEV,YD_GBRAD_PHYS,YD_GBRAD_RR)

  !* Check whether FG-departures are not too large
  DO I = KSTART, KEND
    IF ( BTEST(YD_GBRAD_RR (I) % SCREEN, GBRAD_ACTIVE) ) THEN    
      IF (ABS (YD_GBRAD_RR (I) % OBS  - YD_GBRAD_RR (I) % FW ) > 1.5_JPRB )&
        &   YD_GBRAD_RR (I) % SCREEN = IBSET (YD_GBRAD_RR (I) % SCREEN, GBRAD_FG_DEPAR)
    ENDIF 
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK ('GBRAD_SCREEN',1,ZHOOK_HANDLE)

END SUBROUTINE GBRAD_SCREEN 
