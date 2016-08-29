SUBROUTINE RAINGG_SCREEN (KSTART, KEND, KPROMA, KLEV, &   ! in    : dimensions        
                       & yd_raingg_phys, yd_raingg_rr)     ! in/out: 2d/3d fields


!**** Observation screening for 4D-Var with rain gauge observations

!     P. Lopez  ECMWF    August 2012

!     1. Pre-screening        

!     raingg_screen is called from CALLPAR (ifs/phys_ec)

!     Modifications:

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMRAINGG, ONLY: RAINGG_PHYS_TYPE, RAINGG_RR_TYPE, RAINGG_NO_OBS, &
                   & RAINGG_OBS_RR, RAINGG_SNOW, RAINGG_SEA, &
                   & RAINGG_ORO, RAINGG_FG_DEPAR, RAINGG_ACTIVE, &
                   & NACCLX, KACCL 
USE YOMCST  , ONLY: RTT
   
IMPLICIT NONE
         
!* Common variables
INTEGER (KIND=JPIM), INTENT (IN) :: KSTART, KEND, KPROMA, KLEV

TYPE (RAINGG_PHYS_TYPE), INTENT (INOUT) :: YD_RAINGG_PHYS (KPROMA)
TYPE (RAINGG_RR_TYPE)  , INTENT (INOUT) :: YD_RAINGG_RR   (KPROMA)

!* Local variables
INTEGER (KIND=JPIM) :: I, IACCL

LOGICAL :: LLFOUND_ACTIVE, LLTEST(KPROMA)

! Adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "raingg_obsop.intfb.h"

IF (LHOOK) CALL DR_HOOK ('RAINGG_SCREEN',0,ZHOOK_HANDLE)

! Loop over possible accumulation lengths
DO IACCL = 1, NACCLX

  !* Loop over active profiles
  DO I = KSTART, KEND
  
    !* Skip grid points that are not related to an observation
    IF ( BTEST( YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_NO_OBS ) ) CYCLE
  
    !* RR limits (in log[RR+repslog] space)
    IF (YD_RAINGG_RR (I) % OBS (IACCL) < 0.0_JPRB .OR. YD_RAINGG_RR (I) % OBS (IACCL) > 5.0_JPRB) &
      & YD_RAINGG_RR (I) % SCREEN (IACCL) = IBSET (YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_OBS_RR)
  
    !* Check for sea points
    IF (YD_RAINGG_PHYS (I) % LSM < 0.05_JPRB) &
      & YD_RAINGG_RR (I) % SCREEN (IACCL) = IBSET (YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_SEA)
  
    !* Reject points where ground snowfall is likely to occur (T2m < +2 deg C)
    IF (YD_RAINGG_PHYS (I) % T2M < (RTT + 2.0_JPRB)) &
      & YD_RAINGG_RR (I) % SCREEN (IACCL) = IBSET (YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_SNOW)
  
    !* Reject points where standard deviation of filtered subgrid scale orography is > 100 m.
    IF (YD_RAINGG_PHYS (I) % SDO > 100.0_JPRB) &
      & YD_RAINGG_RR (I) % SCREEN (IACCL) = IBSET (YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_ORO)
  
  ENDDO  ! i-loop

! Loop over possible accumulation lengths
ENDDO

! Look for active observations.
LLFOUND_ACTIVE = .FALSE.
DO IACCL = 1, NACCLX
  LLTEST (KSTART:KEND) = BTEST(YD_RAINGG_RR (KSTART:KEND) % SCREEN (IACCL), RAINGG_ACTIVE)
  LLFOUND_ACTIVE = LLFOUND_ACTIVE .OR. ANY(LLTEST(KSTART:KEND))
ENDDO

IF (LLFOUND_ACTIVE) THEN

  !* Call forward operator
  CALL RAINGG_OBSOP (KSTART, KEND, KPROMA, KLEV, YD_RAINGG_PHYS, YD_RAINGG_RR)

  !* Check whether FG-departures are not too large
  DO IACCL = 1, NACCLX
    DO I = KSTART, KEND
      IF ( BTEST(YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_ACTIVE) ) THEN    
        IF (ABS (YD_RAINGG_RR (I) % OBS (IACCL) - YD_RAINGG_RR (I) % FW (IACCL)) > 1.5_JPRB ) &
          &   YD_RAINGG_RR (I) % SCREEN (IACCL) = IBSET (YD_RAINGG_RR (I) % SCREEN (IACCL), RAINGG_FG_DEPAR)
      ENDIF 
    ENDDO
  ENDDO

ENDIF

IF (LHOOK) CALL DR_HOOK ('RAINGG_SCREEN',1,ZHOOK_HANDLE)

END SUBROUTINE RAINGG_SCREEN 
