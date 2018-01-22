SUBROUTINE RAINGG_OBSOP (ROBHDR, ROBODY, SATHDR, SATBODY, &       
                       & KOBS, KLEV, YDGP)

!**** Observation operator for 4D-Var with rain gauge observations.

!     P. Lopez  ECMWF    August 2012

!     Call observation operator.

!     RAINGG_OBSOP is called from RAINGG_WRAPPER.

! Obs status code bitfield:

!     raingg_active        = 0 --> Observation active if no other bits set
!     raingg_obs_rr        = 1 --> Observed rain amount out of bounds
!     raingg_oro           = 2 --> Rugged terrain in model
!     raingg_sea           = 3 --> Sea or lake point in model
!     raingg_snow          = 4 --> Surface snowfall probable according to model 2m temp.
!     raingg_no_obs        = 5 --> No obs for this grid point (grid point space only)
!     raingg_fg_depar      = 6 --> FG depar outside limit
!     raingg_contaminated  = 7 --> Obs rejected because neighbour on low-res grid rejected
!     raingg_rr_low        = 8 --> FG or OBS rain rate below rr_min
!     raingg_passive       = 9 --> Passive observation

!     Modifications:

!       P. Lopez, May 2017: Moved precip obs operator from model to obs part of IFS.
!                           Moved first-guess departure check from RAINGG_SCREEN.

!-------------------------------------------------------------------------------------

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY : JPIM, JPRB, JPRD
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!* IFS
USE YOMLUN   , ONLY : NULERR
USE YOMRAINGG, ONLY : RAINGG_OK, RAINGG_SEA, RAINGG_RR_LOW, RAINGG_PASSIVE, RAINGG_SNOW, &
                    & RAINGG_FG_DEPAR, RAINGG_ACTIVE, REPSLOG, RR_MIN, KREPTYP, &
                    & NACCLX, KACCL
USE YOMVAR   , ONLY : NSIM4D
USE YOMCT0   , ONLY : NCONF, LIFSTRAJ, LSCREEN
USE YOMVRTL  , ONLY : L131TL
USE YOMNMEV  , ONLY : NR1EVENT
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY : IFS_DBASE_VIEW
USE YOMVAR   , ONLY : NSIM4D, LMONITOR_OBSTATFC

IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW)    , INTENT (INOUT) :: ROBHDR, ROBODY, SATHDR, SATBODY 
INTEGER(KIND=JPIM)  , INTENT (IN)    :: KOBS, KLEV
TYPE(TYPE_GOM_PLUS) , INTENT (IN)    :: YDGP

! Local variables
INTEGER (KIND=JPIM) :: JOBS, IBODY, JBODY, ICMBDY, IVNM, IACC
INTEGER (KIND=JPIM) :: IBITS_SCREEN (KOBS), JACCLEN (KOBS)
REAL    (KIND=JPRB) :: ZPREC_MMH, ZLOGRR_MIN, ZOBSERR, ZREPERR, ZMEANRR
REAL    (KIND=JPRB) :: ZCONV (KOBS), ZOBSVAL (KOBS), ZFGVAL (KOBS)
LOGICAL :: LL_RAINGG_OK

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
   
! Apr-May 2011 coefficients for third-degree order polynomial bias correction
! of RR6h, RR12h and RR24h (points that are rainy in EITHER BG OR OB).
! Based on offline computations of obs-model departures from  forecasts from
! a control T511 L91 4D-Var experiment with SYNOP pressure obs only (fkhu).
REAL (KIND=JPRB) :: ZBCOEF (3,NACCLX)
DATA ZBCOEF / -0.5867_JPRB, 1.5208_JPRB, -0.5977_JPRB,&  ! RR6h
            & -0.2105_JPRB, 0.4536_JPRB, -0.0109_JPRB,&  ! RR12h
            & -0.2184_JPRB, 0.6790_JPRB, -0.2183_JPRB /  ! RR24h

#include "abor1.intfb.h"
#include "fcobs.func.h"

!----------------------------------------------------------------------------------------   

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP',0,ZHOOK_HANDLE)
  
! Equivalent of rr_min in log-space
ZLOGRR_MIN = LOG(RR_MIN + REPSLOG)

! Get data from ODB.
! ==================
DO JOBS = 1, KOBS

  ! Initializations.
  ZOBSVAL (JOBS) = 0.0_JPRB
  ZFGVAL  (JOBS) = 0.0_JPRB
  JACCLEN (JOBS) = -1

  ! Get accumulation length from report type, to compute conversion factor from mm over 
  ! accumulation period to mm/h.
  DO IACC = 1, NACCLX
    IF (ROBHDR%HDR%REPORTYPE(JOBS) == KREPTYP(IACC)) THEN
      JACCLEN(JOBS) = IACC
      ZCONV (JOBS) = 1.0_JPRB / FLOAT(KACCL(IACC))
      EXIT
    ENDIF
  ENDDO
  IF (JACCLEN(JOBS) == -1) THEN
    WRITE(NULERR,*) 'NO VALID REPORTYPE WAS FOUND: ',ROBHDR%HDR%REPORTYPE(JOBS)
    CALL ABOR1(' ERROR RAINGG_OBSOP: ABORT')
  ENDIF

  ! Get precipitation obs status flag.
  IBITS_SCREEN (JOBS) = SATHDR%RAINGG%REPORT_RRFLAG(JOBS)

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
!* Land/sea mask screening in first high resolution trajectory or at beginning of minimization.
!  During minimization, if L131TL=T, this screening will be done in RAINGG_OBSOP_TL.
IF ( (LSCREEN .AND. LIFSTRAJ) .OR. (NCONF == 131 .AND. NSIM4D == 0 .AND. .NOT.L131TL) ) THEN
  !  print*,'Rejecting sea points'
  DO JOBS = 1, KOBS
    !* Reject sea points (resolution dependent) 
    IF (YDGP % LS (JOBS,IH) < 0.05_JPRB) IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), RAINGG_SEA)
  ENDDO
ENDIF

!* Screening in low resolution trajectory at beginning of minimization.
!  During minimization, if L131TL=T, this screening will be done in RAINGG_OBSOP_TL.
IF ( NCONF == 131 .AND. NSIM4D == 0 .AND. .NOT.L131TL ) THEN
!  print*,'Rejecting too low rain values'
  DO JOBS = 1, KOBS
    !* Screen out low precipitation points (mean obs in log-space is used here)
    IF ( YDGP % PREC_ACCUM (JOBS,IH) * ZCONV (JOBS) < RR_MIN .AND. &
       & ZOBSVAL (JOBS) < ZLOGRR_MIN ) &
       & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), RAINGG_RR_LOW)
  ENDDO
ENDIF

! Define first-guess surface precipitation (log-space).
! =====================================================
DO JOBS = 1, KOBS
  IF ( RAINGG_OK (IBITS_SCREEN (JOBS)) ) THEN

    ZPREC_MMH = YDGP % PREC_ACCUM (JOBS,IH) * ZCONV (JOBS)
    ZFGVAL (JOBS) = LOG(ZPREC_MMH + REPSLOG)
  
    IF (LSCREEN) THEN
      !* Check whether FG-departures are not too large (only done at initial screening stage).
      IF ( BTEST(IBITS_SCREEN (JOBS), RAINGG_ACTIVE) ) THEN    
        IF (ABS (ZOBSVAL (JOBS) - ZFGVAL (JOBS) ) > 1.5_JPRB )&
           & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), RAINGG_FG_DEPAR)
      ENDIF 
    ENDIF

  ENDIF
ENDDO

! Put data to ODB.
! ================
DO JOBS = 1, KOBS

  SATHDR%RAINGG%REPORT_RRFLAG(JOBS) = IBITS_SCREEN(JOBS)

  LL_RAINGG_OK = RAINGG_OK (IBITS_SCREEN (JOBS))

  IF (.NOT. LL_RAINGG_OK) THEN 
    ROBHDR%HDR%REPORT_STATUS (JOBS) = ZCHSTAT_REJECT (ROBHDR%HDR%REPORT_STATUS (JOBS))
    ROBHDR%HDR%REPORT_EVENT1 (JOBS) = ZCHEV1 (ROBHDR%HDR%REPORT_EVENT1 (JOBS),NR1EVENT%QC_FAILED)
  ENDIF

  ICMBDY = ROBODY%REPORT_END_ROW(JOBS)+1 - ROBODY%REPORT_START_ROW(JOBS)

  DO JBODY = 1, ICMBDY

    IBODY = ROBODY%REPORT_START_ROW(JOBS) + (JBODY-1)
    IVNM  = ROBODY%BODY%VARNO(IBODY)

    IF (IVNM == VARNO%LNPRC) THEN          
      !* 4D-VAR q/c
      IF (.NOT. LL_RAINGG_OK) THEN       
        ROBODY%BODY%DATUM_STATUS(IBODY) = ZCHSTAT_REJECT (ROBODY%BODY%DATUM_STATUS(IBODY))
      ELSE

        ! Set fixed observation error (in term of log[RR(mm/h) + 1]).
        IF ( BTEST(IBITS_SCREEN(JOBS), RAINGG_PASSIVE) ) THEN 
          ! Passive monitoring case (inflated error).
          ZOBSERR = 100._JPRB
        ELSE
          ! Active case.
          ZOBSERR = 0.05_JPRB
        ENDIF
        ZREPERR = ROBODY%ERRSTAT%REPRES_ERROR(IBODY)
        ROBODY%ERRSTAT%OBS_ERROR(IBODY)       = ZOBSERR                       ! Initial RR obs error.
        ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY) = SQRT(ZOBSERR**2 + ZREPERR**2) ! Final RR obs error.

        IF (LSCREEN) THEN
          ! Average precip between obs and first-guess (in log(RR+1) space).
          ZMEANRR = 0.5_JPRB*(ZOBSVAL(JOBS) + ZFGVAL(JOBS))
          ! Bias correction (polynomial fit) in log(RR+1) space.
          IF (.NOT. LMONITOR_OBSTATFC) THEN
            ROBODY%BODY%BIASCORR(IBODY) = ZBCOEF(1,JACCLEN(JOBS)) * ZMEANRR    &
                                                      & + ZBCOEF(2,JACCLEN(JOBS)) * ZMEANRR**2 &
                                                      & + ZBCOEF(3,JACCLEN(JOBS)) * ZMEANRR**3
!LLL Test with no bias correction (other than for wind-induced bias)
!LLL            ROBODY%BODY%BIASCORR(IBODY) = 0.0_JPRB
          ENDIF
        ENDIF

        ! Save first-guess value to ODB.
        SATBODY%RAINGG_BODY%RRVALUE(IBODY) = ZFGVAL(JOBS)
      ENDIF
    ENDIF

  ENDDO
ENDDO


IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP',1,ZHOOK_HANDLE) 

END SUBROUTINE RAINGG_OBSOP
