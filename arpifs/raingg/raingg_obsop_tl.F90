SUBROUTINE RAINGG_OBSOP_TL (ROBHDR, ROBODY, SATHDR, SATBODY, &    
                          & KOBS, KLEV, YDGP5, YDGP)

!**** Observation operator for 4D-Var with rain gauge observations (tangent-linear).

!     P. Lopez  ECMWF    August 2012

!     Call TL of observation operator.

!     RAINGG_OBSOP_TL is called from RAINGG_WRAPPER.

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

!-------------------------------------------------------------------------------------

!**** MODULES      

!* KIND     
USE PARKIND1, ONLY : JPIM, JPRB, JPRD
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!* IFS
USE YOMRAINGG     , ONLY : RAINGG_OK, RAINGG_PASSIVE, REPSLOG, KREPTYP, NACCLX, KACCL
USE GOM_PLUS      , ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE  , ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY : IFS_DBASE_VIEW

IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW)    , INTENT (INOUT) :: ROBHDR, ROBODY, SATHDR, SATBODY
INTEGER(KIND=JPIM)  , INTENT (IN)    :: KOBS, KLEV
TYPE(TYPE_GOM_PLUS) , INTENT (IN)    :: YDGP5
TYPE(TYPE_GOM_PLUS) , INTENT (IN)    :: YDGP

! Local variables
INTEGER (KIND=JPIM) :: JOBS, IBODY, JBODY, ICMBDY, IVNM, IACC
INTEGER (KIND=JPIM) :: IBITS_SCREEN (KOBS)
REAL    (KIND=JPRB) :: ZPREC_MMH_FW, ZPREC_MMH_TL, ZOBSERR
REAL    (KIND=JPRB) :: ZCONV (KOBS), ZVAL_TL (KOBS)
LOGICAL :: LL_RAINGG_OK

REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
#include "fcobs.func.h"

!----------------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP_TL',0,ZHOOK_HANDLE)
  
! Get data from ODB.
! ==================
DO JOBS = 1, KOBS
  ! Initialization.
  ZVAL_TL (JOBS) = 0.0_JPRB

  ! Get accumulation length from report type, to compute conversion factor from mm over 
  ! accumulation period to mm/h.
  DO IACC = 1, NACCLX
    IF (ROBHDR%HDR%REPORTYPE(JOBS) == KREPTYP(IACC)) THEN
      ZCONV (JOBS) = 1.0_JPRB / FLOAT(KACCL(IACC))
      EXIT
    ENDIF
  ENDDO

  ! Get precipitation obs status flag.
  IBITS_SCREEN (JOBS) = SATHDR%RAINGG%REPORT_RRFLAG(JOBS)
ENDDO
    
! Define first-guess and TL perturbation of surface precipitation (log-space).
! ============================================================================
DO JOBS = 1, KOBS
  IF ( RAINGG_OK (IBITS_SCREEN (JOBS)) ) THEN
    ZPREC_MMH_FW = YDGP5 % PREC_ACCUM (JOBS,IH) * ZCONV (JOBS)
    ZPREC_MMH_TL = YDGP  % PREC_ACCUM (JOBS,IH) * ZCONV (JOBS)
  
    ZVAL_TL (JOBS) = ZPREC_MMH_TL / (ZPREC_MMH_FW + REPSLOG)
  ENDIF
ENDDO

! Put data to ODB.
! ================
DO JOBS = 1, KOBS

  SATHDR%RAINGG%REPORT_RRFLAG(JOBS) = IBITS_SCREEN(JOBS)

  LL_RAINGG_OK = RAINGG_OK (IBITS_SCREEN (JOBS))

  ICMBDY = ROBODY%REPORT_END_ROW(JOBS)+1 - ROBODY%REPORT_START_ROW(JOBS)

  DO JBODY = 1, ICMBDY

    IBODY = ROBODY%REPORT_START_ROW(JOBS) + (JBODY-1)
    IVNM  = ROBODY%BODY%VARNO(IBODY)

    IF (IVNM == VARNO%LNPRC) THEN          
      !* 4D-VAR q/c
      IF (.NOT. LL_RAINGG_OK) THEN       
        ROBODY%BODY%DATUM_STATUS(IBODY) = ZCHSTAT_REJECT (ROBODY%BODY%DATUM_STATUS(IBODY))
      ELSE
        ! Save TL value to ODB.
        SATBODY%RAINGG_BODY%RRVALUETL(IBODY) = ZVAL_TL(JOBS)
      ENDIF
    ENDIF

  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP_TL',1,ZHOOK_HANDLE) 

END SUBROUTINE RAINGG_OBSOP_TL
