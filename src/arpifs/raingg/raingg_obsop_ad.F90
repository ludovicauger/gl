SUBROUTINE RAINGG_OBSOP_AD (ROBHDR, ROBODY, SATHDR, SATBODY, &       
                          & KOBS, KLEV, YDGP5, YDGP)

!**** Observation operator for 4D-Var with rain gauge observations (adjoint).

!     P. Lopez  ECMWF    August 2012

!     Call adjoint of observation operator.

!     RAINGG_OBSOP_AD is called from RAINGG_WRAPPER.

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
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK

!* IFS
USE YOMRAINGG, ONLY : RAINGG_OK, REPSLOG, NACCLX, KACCL, KREPTYP 
USE GOM_PLUS , ONLY : TYPE_GOM_PLUS, IH
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY : IFS_DBASE_VIEW

IMPLICIT NONE
          
!* Common variables
TYPE(IFS_DBASE_VIEW)      , INTENT (INOUT) :: ROBHDR, ROBODY, SATHDR, SATBODY 
INTEGER(KIND=JPIM)    , INTENT (IN)    :: KOBS, KLEV
TYPE(TYPE_GOM_PLUS)   , INTENT (IN)    :: YDGP5
TYPE(TYPE_GOM_PLUS)   , INTENT (INOUT) :: YDGP

! Local variables
INTEGER (KIND=JPIM) :: JOBS, IBODY, JBODY, ICMBDY, IVNM, IACC
INTEGER (KIND=JPIM) :: IBITS_SCREEN (KOBS)
REAL    (KIND=JPRB) :: ZPREC_MMH_FW, ZPREC_MMH_AD
REAL    (KIND=JPRB) :: ZCONV (KOBS), ZVAL_AD (KOBS)

REAL (KIND=JPRB) :: ZHOOK_HANDLE
    
!----------------------------------------------------------------------------------------   

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP_AD',0,ZHOOK_HANDLE)
  
! Get data from ODB.
! ==================
DO JOBS = 1, KOBS
  ! Get accumulation length from report type, to compute conversion factor from mm over 
  ! accumulation period to mm/h.
  DO IACC = 1, NACCLX
    IF (ROBHDR%HDR%REPORTYPE(JOBS) == KREPTYP(IACC)) THEN
      ZCONV (JOBS) = 1.0_JPRB / FLOAT(KACCL(IACC))
      EXIT
    ENDIF
  ENDDO

  ! Initialize gom plus precipitation adjoint variable to zero.
  YDGP % PREC_ACCUM (JOBS,IH) = 0.0_JPRB

  ! Get precipitation obs status flag.
  IBITS_SCREEN (JOBS) = SATHDR%RAINGG%REPORT_RRFLAG(JOBS)

  ICMBDY = ROBODY%REPORT_END_ROW(JOBS)+1 - ROBODY%REPORT_START_ROW(JOBS)

  DO JBODY = 1, ICMBDY
    IBODY = ROBODY%REPORT_START_ROW(JOBS) + (JBODY-1)
    IVNM  = ROBODY%BODY%VARNO(IBODY)

    ! Make sure we only look at precipitation body entries.
    IF ( IVNM /= VARNO%LNPRC ) CYCLE

    ! Get input adjoint gradient.
    ZVAL_AD (JOBS) = SATBODY%RAINGG_BODY%RRVALUEAD(IBODY)
  ENDDO

ENDDO
    
! Define trajectory value and adjoint gradient of surface precipitation (log-space)
DO JOBS = 1, KOBS
  IF ( RAINGG_OK (IBITS_SCREEN (JOBS)) ) THEN
    ZPREC_MMH_FW = YDGP5 % PREC_ACCUM (JOBS,IH) * ZCONV (JOBS)
    ZPREC_MMH_AD = ZVAL_AD (JOBS) / (ZPREC_MMH_FW + REPSLOG)
    ZVAL_AD (JOBS) = 0.0_JPRB
  
    YDGP % PREC_ACCUM (JOBS,IH) = YDGP % PREC_ACCUM (JOBS,IH) + ZPREC_MMH_AD * ZCONV (JOBS)
    ZPREC_MMH_AD = 0.0_JPRB
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK ('RAINGG_OBSOP_AD',1,ZHOOK_HANDLE) 

END SUBROUTINE RAINGG_OBSOP_AD
