SUBROUTINE GBRAD_SCREEN (ROBHDR, ROBODY, SATHDR, SATBODY, &       
                       & KOBS, KLEV, YDEPHY, YDGP)

!**** Initial screening for 4D-Var with radar precipitation observations.

!     P. Lopez  ECMWF    December 2008

!     Pre-screening. 

!     GBRAD_SCREEN is called from GBRAD_WRAPPER.

! Obs status code bitfield:

!     gbrad_active       = 0 --> Observation active if no other bits set
!     gbrad_obs_rr       = 1 --> Observed TB out of bounds
!     gbrad_anaprop      = 2 --> Anomalous propagation in model
!     gbrad_sea          = 3 --> Sea or lake point in model
!     gbrad_snow         = 4 --> Surface snowfall probable according to model 2m temp.
!     gbrad_no_obs       = 5 --> No obs for this grid point (grid point space only)
!     gbrad_fg_depar     = 6 --> FG depar outside limit
!     gbrad_contaminated = 7 --> Obs rejected because neighbour on low-res grid rejected
!     gbrad_rr_low       = 8 --> FG or OBS rain rate below rr_min
!     gbrad_passive      = 9 --> Passive observation

!     Modifications:

!       P. Lopez, May 2017: Moved precip obs operator from model to obs part of IFS.
!                           Moved first-guess departure check to GBRAD_OBSOP.

!-------------------------------------------------------------------------------------

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY : JPIM, JPRB, JPRD
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!* IFS
USE YOMCST  , ONLY : RTT
USE YOMGBRAD, ONLY : GBRAD_OK, GBRAD_NO_OBS, GBRAD_OBS_RR, GBRAD_SNOW, GBRAD_SEA, &
                   & GBRAD_ANAPROP, GBRAD_ACTIVE, GBRAD_RR_LOW, REPSLOG, RR_MIN
USE YOEPHY  , ONLY : TEPHY
USE YOMNMEV , ONLY : NR1EVENT
USE GOM_PLUS, ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

IMPLICIT NONE
         
!* Common variables
TYPE(IFS_DBASE_VIEW)    , INTENT (INOUT) :: ROBHDR, ROBODY, SATHDR, SATBODY
INTEGER(KIND=JPIM)  , INTENT (IN)    :: KOBS, KLEV
TYPE(TEPHY)         , INTENT (IN)    :: YDEPHY
TYPE(TYPE_GOM_PLUS) , INTENT (IN)    :: YDGP

!* Local variables
INTEGER (KIND=JPIM) :: JOBS, IBODY, JBODY, ICMBDY, IVNM
INTEGER (KIND=JPIM) :: IBITS_SCREEN (KOBS)
REAL (KIND=JPRB)    :: ZDNDZ_MIN (KOBS), ZOBSVAL (KOBS)
REAL (KIND=JPRB)    :: ZREFRAC (KOBS,KLEV)
REAL (KIND=JPRB)    :: ZCONV, ZLOGRR_MIN

! Adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!* INTERFACES
#include "gbrad_refrac.intfb.h"
#include "fcobs.func.h"

!----------------------------------------------------------------------------------------
    
IF (LHOOK) CALL DR_HOOK ('GBRAD_SCREEN',0,ZHOOK_HANDLE)

! Conversion factor from mm over accumulation period to mm/h.
ZCONV = 3600._JPRB / FLOAT(YDEPHY%NPRACCL)
! Equivalent of rr_min in log-space.
ZLOGRR_MIN = LOG(RR_MIN + REPSLOG)

! Get data from ODB.
! ==================
DO JOBS = 1, KOBS
  ! Initializations.
  ZOBSVAL (JOBS) = 0.0_JPRB
  IBITS_SCREEN (JOBS) = IBSET(0,GBRAD_ACTIVE)

  ICMBDY = ROBODY%REPORT_END_ROW(JOBS)+1 - ROBODY%REPORT_START_ROW(JOBS)

  DO JBODY = 1, ICMBDY
    IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)
    IVNM  = ROBODY%BODY%VARNO(IBODY)

    ! Make sure we only look at precipitation body entries.
    IF ( IVNM /= VARNO%LNPRC ) CYCLE

    ! Get obs value.
    ZOBSVAL (JOBS) = ROBODY%BODY%OBSVALUE(IBODY)
  ENDDO
ENDDO

! Screening.
! ==========
DO JOBS = 1, KOBS
  !* RR limits (in log[RR+repslog] space).
  IF (ZOBSVAL (JOBS) < 0.0_JPRB .OR. ZOBSVAL (JOBS) > 5.0_JPRB) &
    & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), GBRAD_OBS_RR)

  !* Reject sea points.
  IF (YDGP % LS (JOBS,IH) < 0.5_JPRB) &
    & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), GBRAD_SEA)

  !* Identify points where ground snowfall is likely to occur (T2m < +1 deg C).
  IF (YDGP % T2M (JOBS,IH) < (RTT + 1.0_JPRB)) &
    & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), GBRAD_SNOW)
ENDDO

!* Refractivity check to identify anomalous propagation conditions.
!* Compute atmospheric refractivity profile and its minimum gradient
!  inside the lower troposphere.
CALL GBRAD_REFRAC (KOBS, KLEV, YDGP, ZREFRAC, ZDNDZ_MIN)

DO JOBS = 1, KOBS
  ! Reject observations likely to be affected by ducting.
  IF (ZDNDZ_MIN (JOBS) <= -0.157_JPRB)&
    & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), GBRAD_ANAPROP)
ENDDO

!* Screen out low precipitation points (obs in log-space is used here).
! print*,'Rejecting too low rain values'
DO JOBS = 1, KOBS
  IF ( YDGP % PREC_ACCUM (JOBS,IH) * ZCONV < RR_MIN .OR. ZOBSVAL(JOBS) < ZLOGRR_MIN ) &
      & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), GBRAD_RR_LOW)
ENDDO

! Put data to ODB.
! ================
DO JOBS = 1, KOBS
  SATHDR%GBRAD%REPORT_RRFLAG(JOBS) = IBITS_SCREEN(JOBS)

  IF (.NOT. GBRAD_OK (IBITS_SCREEN (JOBS))) THEN 
    ROBHDR%HDR%REPORT_STATUS (JOBS) = ZCHSTAT_REJECT (ROBHDR%HDR%REPORT_STATUS (JOBS))
    ROBHDR%HDR%REPORT_EVENT1 (JOBS) = ZCHEV1 (ROBHDR%HDR%REPORT_EVENT1 (JOBS),NR1EVENT%QC_FAILED)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK ('GBRAD_SCREEN',1,ZHOOK_HANDLE)

END SUBROUTINE GBRAD_SCREEN 
