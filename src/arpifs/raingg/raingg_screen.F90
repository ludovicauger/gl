SUBROUTINE RAINGG_SCREEN (ROBHDR, ROBODY, SATHDR, SATBODY, &       
                        & KOBS, KLEV, YDGP)


!**** Observation screening for 4D-Var with rain gauge observations

!     P. Lopez  ECMWF    August 2012

!     Pre-screening.        

!     RAINGG_SCREEN is called from RAINGG_WRAPPER.

!     Modifications:

!       P. Lopez, June 2017: Moved precip obs operator from model to obs part of IFS.
!                            Moved first-guess departure check to RAINGG_OBSOP.

!-------------------------------------------------------------------------------------

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB, JPRD
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

   !* IFS
USE YOMCST   , ONLY : RTT
USE YOMRAINGG, ONLY : RAINGG_OK, RAINGG_NO_OBS, RAINGG_OBS_RR, RAINGG_SNOW, RAINGG_SEA, &
                    & RAINGG_ORO, RAINGG_ACTIVE   
USE YOMNMEV  , ONLY : NR1EVENT
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY : IFS_DBASE_VIEW

IMPLICIT NONE
         
!* Common variables
TYPE(IFS_DBASE_VIEW)    , INTENT (INOUT) :: ROBHDR, ROBODY, SATHDR, SATBODY
INTEGER(KIND=JPIM)  , INTENT (IN)    :: KOBS, KLEV
TYPE(TYPE_GOM_PLUS) , INTENT (IN)    :: YDGP

!* Local variables
INTEGER (KIND=JPIM) :: JOBS, IBODY, JBODY, ICMBDY, IVNM
INTEGER (KIND=JPIM) :: IBITS_SCREEN (KOBS)
REAL (KIND=JPRB)    :: ZOBSVAL (KOBS)

! Adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
#include "fcobs.func.h"

!----------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK ('RAINGG_SCREEN',0,ZHOOK_HANDLE)

! Get data from ODB.
! ==================
DO JOBS = 1, KOBS
  ! Initializations.
  ZOBSVAL (JOBS) = 0.0_JPRB
  IBITS_SCREEN (JOBS) = IBSET(0,RAINGG_ACTIVE)

  ICMBDY = ROBODY%REPORT_END_ROW(JOBS)+1 - ROBODY%REPORT_START_ROW(JOBS)

  DO JBODY = 1, ICMBDY
    IBODY = ROBODY%REPORT_START_ROW(JOBS) + (JBODY-1)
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
!LLL    !* Skip grid points that are not related to an observation
!LLL    IF ( BTEST( IBITS_SCREEN (JOBS), RAINGG_NO_OBS ) ) CYCLE

  !* RR limits (in log[RR+repslog] space).
  IF (ZOBSVAL (JOBS) < 0.0_JPRB .OR. ZOBSVAL (JOBS) > 5.0_JPRB) &
    & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), RAINGG_OBS_RR)

  !* Check for sea points.
  IF (YDGP % LS (JOBS,IH) < 0.05_JPRB) &
    & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), RAINGG_SEA)

  !* Reject points where ground snowfall is likely to occur (T2m < +2 deg C).
  IF (YDGP % T2M (JOBS,IH) < (RTT + 2.0_JPRB)) &
    & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), RAINGG_SNOW)

  !* Reject points where standard deviation of filtered subgrid scale orography is > 100 m.
  IF (YDGP % SDFOR (JOBS,IH) > 100.0_JPRB) &
    & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), RAINGG_ORO)
ENDDO

! Put data to ODB.
! ================
DO JOBS = 1, KOBS
  SATHDR%RAINGG%REPORT_RRFLAG(JOBS) = IBITS_SCREEN(JOBS)
  
  IF (.NOT. RAINGG_OK (IBITS_SCREEN (JOBS))) THEN 
    ROBHDR%HDR%REPORT_STATUS(JOBS) = ZCHSTAT_REJECT(ROBHDR%HDR%REPORT_STATUS(JOBS))
    ROBHDR%HDR%REPORT_EVENT1(JOBS) = ZCHEV1(ROBHDR%HDR%REPORT_EVENT1(JOBS),NR1EVENT%QC_FAILED)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK ('RAINGG_SCREEN',1,ZHOOK_HANDLE)

END SUBROUTINE RAINGG_SCREEN 
