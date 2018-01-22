SUBROUTINE GBRAD_OBSOP_TL (ROBODY, SATHDR, SATBODY, &       
                         & KOBS, KLEV, YDEPHY, YDGP5, YDGP)

!**** Observation operator for 4D-Var with radar precipitation observations (tangent-linear).

!     P. Lopez  ECMWF    December 2008

!     Call TL of observation operator.

!     GBRAD_OBSOP_TL is called from GBRAD_WRAPPER.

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
USE PARKIND1, ONLY: JPIM, JPRB, JPRD
USE YOMHOOK , ONLY: LHOOK, DR_HOOK

!* IFS
USE YOMVAR  , ONLY : NSIM4D
USE YOMCT0  , ONLY : NCONF
USE YOMVRTL , ONLY : L131TL
USE YOMGBRAD, ONLY : GBRAD_OK, GBRAD_SEA, REPSLOG
USE YOEPHY  , ONLY : TEPHY
USE GOM_PLUS, ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE, ONLY : VARNO
USE DBASE_VIEW_MOD, ONLY : DBASE_VIEW
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW

IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW)      , INTENT (INOUT) :: ROBODY, SATHDR, SATBODY
INTEGER(KIND=JPIM)    , INTENT (IN)    :: KOBS, KLEV
TYPE(TEPHY)           , INTENT (IN)    :: YDEPHY
TYPE(TYPE_GOM_PLUS)   , INTENT (IN)    :: YDGP5
TYPE(TYPE_GOM_PLUS)   , INTENT (IN)    :: YDGP

! Local variables
INTEGER (KIND=JPIM) :: JOBS, IBODY, JBODY, ICMBDY, IVNM
INTEGER (KIND=JPIM) :: IBITS_SCREEN (KOBS)
REAL    (KIND=JPRB) :: ZCONV, ZPREC_MMH_FW, ZPREC_MMH_TL, ZOBSERR
REAL    (KIND=JPRB) :: ZOBSVAL (KOBS), ZVAL_TL (KOBS)
LOGICAL :: LL_GBRAD_OK

! adjustment variables
REAL (KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"

!----------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP_TL',0,ZHOOK_HANDLE)

! Conversion factor from mm over accumulation period to mm/h.
ZCONV = 3600._JPRB / FLOAT(YDEPHY%NPRACCL)

! Get data from ODB.
! ==================
DO JOBS = 1, KOBS
  ! Initialization.
  ZVAL_TL (JOBS) = 0.0_JPRB

  ! Get precipitation obs status flag.
  IBITS_SCREEN (JOBS) = SATHDR%GBRAD%REPORT_RRFLAG(JOBS)
ENDDO

! Additional screening based on low resolution trajectory at beginning of each minimization.
! ==========================================================================================
!IF (NCONF == 131 .AND. NSIM4D == 0 .AND. L131TL) THEN
!* Screen out sea points.
!  print*,'Rejecting sea points'
  DO JOBS = 1, KOBS
    IF (YDGP5 % LS (JOBS,IH) < 0.5_JPRB) IBITS_SCREEN (JOBS) = IBSET (IBITS_SCREEN (JOBS), GBRAD_SEA)
  ENDDO
!ENDIF

! Define trajectory value and TL perturbation of surface precipitation (log-space).
! =================================================================================
DO JOBS = 1, KOBS
  IF ( GBRAD_OK (IBITS_SCREEN (JOBS)) ) THEN
    ZPREC_MMH_FW = YDGP5 % PREC_ACCUM (JOBS,IH) * ZCONV
    ZPREC_MMH_TL = YDGP  % PREC_ACCUM (JOBS,IH) * ZCONV

    ZVAL_TL (JOBS) = ZPREC_MMH_TL / (ZPREC_MMH_FW + REPSLOG)
  ENDIF
ENDDO

! Put data to ODB.
! ================
DO JOBS = 1, KOBS

  SATHDR%GBRAD%REPORT_RRFLAG(JOBS) = IBITS_SCREEN(JOBS)

  LL_GBRAD_OK = GBRAD_OK (IBITS_SCREEN (JOBS))

  ICMBDY = ROBODY%REPORT_END_ROW(JOBS)+1 - ROBODY%REPORT_START_ROW(JOBS)

  DO JBODY = 1, ICMBDY

    IBODY = ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)
    IVNM  = ROBODY%BODY%VARNO(IBODY)

    IF (IVNM == VARNO%LNPRC) THEN          
      !* 4D-VAR q/c
      IF (.NOT. LL_GBRAD_OK) THEN       
        ROBODY%BODY%DATUM_STATUS(IBODY) = ZCHSTAT_REJECT (ROBODY%BODY%DATUM_STATUS(IBODY))
      ELSE
        ! Save TL value to ODB.
        SATBODY%GBRAD_BODY%RRVALUETL(IBODY) = ZVAL_TL(JOBS)
      ENDIF
    ENDIF

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK ('GBRAD_OBSOP_TL',1,ZHOOK_HANDLE) 

END SUBROUTINE GBRAD_OBSOP_TL
