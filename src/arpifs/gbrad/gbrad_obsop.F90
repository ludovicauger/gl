SUBROUTINE GBRAD_OBSOP (ROBHDR, ROBODY, SATHDR, SATBODY, &       
                      & KOBS, KLEV, YDEPHY, YDGP)

!**** Observation operator for 4D-Var with radar precipitation observations.

!     P. Lopez  ECMWF    December 2008

!     Call observation operator (including ODB transfers).

!     GBRAD_OBSOP is called from GBRAD_WRAPPER.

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


! Modifications:

!     P. Lopez, May 2017: Moved precip obs operator from model to obs part of IFS.
!                         Moved first-guess departure check from GBRAD_SCREEN.

!-------------------------------------------------------------------------------------

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY : JPIM, JPRB, JPRD
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!* IFS
USE YOMGBRAD, ONLY : GBRAD_OK, GBRAD_SEA, GBRAD_PASSIVE, GBRAD_SNOW, &
                   & GBRAD_FG_DEPAR, GBRAD_ACTIVE, REPSLOG
USE YOMVAR  , ONLY : NSIM4D
USE YOMCT0  , ONLY : NCONF, LIFSTRAJ, LSCREEN
USE YOMVRTL , ONLY : L131TL
USE YOEPHY  , ONLY : TEPHY
USE YOMNMEV , ONLY : NR1EVENT
USE GOM_PLUS, ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

!LLL
!LLL use yomlun  , only : nulerr
!LLL use yomcst  , only : rpi
!LLL

IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW)    , INTENT (INOUT) :: ROBHDR, ROBODY, SATHDR, SATBODY 
INTEGER(KIND=JPIM)  , INTENT (IN)    :: KOBS, KLEV
TYPE(TEPHY)         , INTENT (IN)    :: YDEPHY
TYPE(TYPE_GOM_PLUS) , INTENT (IN)    :: YDGP

! Local variables
INTEGER (KIND=JPIM) :: JOBS, IBODY, JBODY, ICMBDY, IVNM
INTEGER (KIND=JPIM) :: IBITS_SCREEN (KOBS)
REAL    (KIND=JPRB) :: ZCONV, ZPREC_MMH, ZOBSERR
REAL    (KIND=JPRB) :: ZOBSVAL (KOBS), ZFGVAL (KOBS)
LOGICAL :: LL_GBRAD_OK

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE

!LLL
!LLL real(kind=jprb) ::z180pi
!LLL

#include "fcobs.func.h"

!----------------------------------------------------------------------------------------
    
IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP',0,ZHOOK_HANDLE)
  
! Conversion factor from mm over accumulation period to mm/h.
ZCONV = 3600._JPRB / FLOAT(YDEPHY%NPRACCL)

!LLL
!LLL z180pi = 180._jprb / rpi
!LLL write(nulerr,'(a,1x,i5)') 'GBRAD_OBSOP 1: KOBS = ',kobs
!LLL

! Get data from ODB.
! ==================
DO JOBS = 1, KOBS

  ! Initializations.
  ZOBSVAL (JOBS) = 0.0_JPRB
  ZFGVAL  (JOBS) = 0.0_JPRB

  ! Get precipitation obs status flag.
  IBITS_SCREEN (JOBS) = SATHDR%GBRAD%REPORT_RRFLAG(JOBS)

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
!* Land/sea mask screening at beginning of each lower resolution minimization.
!  When L131TL=T, this screening is done in GBRAD_OBSOP_TL.
!IF ( NCONF == 131 .AND. NSIM4D == 0 .AND. .NOT.L131TL ) THEN
! print*,'Rejecting sea points'
  DO JOBS = 1, KOBS
    !* Reject sea points (resolution dependent).
    IF (YDGP % LS (JOBS,IH) < 0.5_JPRB) IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), GBRAD_SEA)
  ENDDO
!ENDIF

! Define first-guess surface precipitation (log-space).
! =====================================================
DO JOBS = 1, KOBS
  IF ( GBRAD_OK (IBITS_SCREEN (JOBS)) ) THEN

    ZPREC_MMH = YDGP % PREC_ACCUM (JOBS,IH) * ZCONV
    ZFGVAL (JOBS) = LOG(ZPREC_MMH + REPSLOG)

    IF (LSCREEN .AND. LIFSTRAJ) THEN
      !* Check whether FG-departures are not too large (only done at initial screening stage).
      IF ( BTEST(IBITS_SCREEN (JOBS), GBRAD_ACTIVE) ) THEN    
        IF (ABS (ZOBSVAL (JOBS) - ZFGVAL (JOBS) ) > 1.5_JPRB )&
           & IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), GBRAD_FG_DEPAR)
      ENDIF 
    ENDIF
!LLL
!LLL    if ( lscreen .and. btest(ibits_screen (jobs), gbrad_active) ) then    
!LLL      write(nulerr,'(a,i4,2(1x,f8.3),i4,3(1x,f10.7))') &
!LLL             & 'GBRAD_OBSOP 2: JOBS, LON, LAT, IBITS_SCREEN, YDGP%PREC_ACCUM, ZOBSVAL, ZFGVAL = ',&
!LLL             & jobs, ydgp % lon (jobs,ih) * z180pi, ydgp % lat (jobs,ih) * z180pi, &
!LLL             & ibits_screen(jobs), ydgp % prec_accum (jobs,ih), zobsval(jobs), zfgval(jobs)
!LLL    endif
!LLL
  ENDIF
ENDDO

! Put data to ODB.
! ================
DO JOBS = 1, KOBS

  SATHDR%GBRAD%REPORT_RRFLAG(JOBS) = IBITS_SCREEN(JOBS)

  LL_GBRAD_OK = GBRAD_OK (IBITS_SCREEN (JOBS))

  IF (.NOT. LL_GBRAD_OK) THEN 
    ROBHDR%HDR%REPORT_STATUS(JOBS) = ZCHSTAT_REJECT (ROBHDR%HDR%REPORT_STATUS(JOBS))
    ROBHDR%HDR%REPORT_EVENT1(JOBS) = ZCHEV1 (ROBHDR%HDR%REPORT_EVENT1(JOBS),NR1EVENT%QC_FAILED)
  ENDIF

  ICMBDY = ROBODY%REPORT_END_ROW(JOBS)+1 - ROBODY%REPORT_START_ROW(JOBS)

  DO JBODY = 1, ICMBDY

    IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)
    IVNM  = ROBODY%BODY%VARNO(IBODY)

    IF (IVNM == VARNO%LNPRC) THEN          
      !* 4D-VAR q/c
      IF (.NOT. LL_GBRAD_OK) THEN       
        ROBODY%BODY%DATUM_STATUS(IBODY) = ZCHSTAT_REJECT (ROBODY%BODY%DATUM_STATUS(IBODY))
      ELSE
        ! Set fixed observation error (in term of log[RR(mm/h) + 1]).
        IF ( BTEST(IBITS_SCREEN(JOBS), GBRAD_PASSIVE) ) THEN 
          ! Passive monitoring case (inflated error).
          ZOBSERR = 100._JPRB
        ELSE
          ! Active case.
          IF ( BTEST(IBITS_SCREEN(JOBS), GBRAD_SNOW) ) THEN
            ZOBSERR = 0.1_JPRB
          ELSE
            ZOBSERR = 0.2_JPRB
          ENDIF
        ENDIF
        ! Save obs error to ODB.
        ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY) = ZOBSERR
        IF(LSCREEN)ROBODY%ERRSTAT%OBS_ERROR(IBODY) = ZOBSERR

        ! Save first-guess value to ODB.
        SATBODY%GBRAD_BODY%RRVALUE(IBODY) = ZFGVAL(JOBS)
      ENDIF
    ENDIF

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP',1,ZHOOK_HANDLE) 

END SUBROUTINE GBRAD_OBSOP
