SUBROUTINE GBRAD_OBSOP_AD (ROBODY, SATHDR, SATBODY, &       
                         & KOBS, KLEV, YDEPHY, YDGP5, YDGP)

!**** Observation operator for 4D-Var with radar precipitation observations (adjoint).

!     P. Lopez  ECMWF    December 2008

!     Call adjoint of observation operator.

!     GBRAD_OBSOP_AD is called from GBRAD_WRAPPER.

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

!-------------------------------------------------------------------------------------

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY: JPIM, JPRB
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMGBRAD, ONLY : GBRAD_OK, REPSLOG  
USE YOEPHY  , ONLY : TEPHY
USE GOM_PLUS, ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW)      , INTENT (INOUT) :: ROBODY, SATHDR, SATBODY
INTEGER(KIND=JPIM)    , INTENT (IN)    :: KOBS, KLEV
TYPE(TEPHY)           , INTENT (IN)    :: YDEPHY
TYPE(TYPE_GOM_PLUS)   , INTENT (IN)    :: YDGP5
TYPE(TYPE_GOM_PLUS)   , INTENT (INOUT) :: YDGP

! Local variables
INTEGER (KIND=JPIM) :: JOBS, IBODY, JBODY, ICMBDY, IVNM
INTEGER (KIND=JPIM) :: IBITS_SCREEN (KOBS)
REAL    (KIND=JPRB) :: ZCONV, ZPREC_MMH_FW, ZPREC_MMH_AD
REAL    (KIND=JPRB) :: ZVAL_AD (KOBS)

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!----------------------------------------------------------------------------------------   

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP_AD',0,ZHOOK_HANDLE)
  
! Conversion factor from mm over accumulation period to mm/h
ZCONV = 3600._JPRB / FLOAT(YDEPHY%NPRACCL)

! Get data from ODB.
! ==================
DO JOBS = 1, KOBS
  ! Initialize gom plus precipitation adjoint variable to zero.
  YDGP % PREC_ACCUM (JOBS,IH) = 0.0_JPRB

  ! Get precipitation obs status flag.
  IBITS_SCREEN (JOBS) = SATHDR%GBRAD%REPORT_RRFLAG(JOBS)

  ICMBDY = ROBODY%REPORT_END_ROW(JOBS)+1 - ROBODY%REPORT_START_ROW(JOBS)

  DO JBODY = 1, ICMBDY
    IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)
    IVNM  = ROBODY%BODY%VARNO(IBODY)

    ! Make sure we only look at precipitation body entries.
    IF ( IVNM /= VARNO%LNPRC ) CYCLE

    ! Get input adjoint gradient.
    ZVAL_AD (JOBS) = SATBODY%GBRAD_BODY%RRVALUEAD(IBODY)
  ENDDO
ENDDO

! Define trajectory value and adjoint gradient of surface precipitation (log-space)
DO JOBS = 1, KOBS
  IF ( GBRAD_OK (IBITS_SCREEN (JOBS)) ) THEN
    ZPREC_MMH_FW = YDGP5 % PREC_ACCUM (JOBS,IH) * ZCONV
    ZPREC_MMH_AD = ZVAL_AD (JOBS) / (ZPREC_MMH_FW + REPSLOG)
    ZVAL_AD (JOBS) = 0.0_JPRB

    YDGP % PREC_ACCUM (JOBS,IH) = YDGP % PREC_ACCUM (JOBS,IH) + ZPREC_MMH_AD * ZCONV
    ZPREC_MMH_AD = 0.0_JPRB
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP_AD',1,ZHOOK_HANDLE) 

END SUBROUTINE GBRAD_OBSOP_AD
