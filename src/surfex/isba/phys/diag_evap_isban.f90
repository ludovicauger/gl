!####################
MODULE MODI_DIAG_EVAP_ISBA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!####################
!
INTERFACE
!
       SUBROUTINE DIAG_EVAP_ISBA_n (PTSTEP,KMASK,KSIZE,KPATCH)
!
       REAL,    INTENT(IN)               :: PTSTEP        ! time step
       INTEGER, INTENT(IN)               :: KSIZE, KPATCH
       INTEGER, DIMENSION(:), INTENT(IN) :: KMASK

!
       END SUBROUTINE DIAG_EVAP_ISBA_n
!
END INTERFACE
!
END MODULE MODI_DIAG_EVAP_ISBA_n
!     ###############################################################################
SUBROUTINE DIAG_EVAP_ISBA_n(PTSTEP,KMASK,KSIZE,KPATCH)
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ###############################################################################
!
!!****  *DIAG_EVAP-ISBA_n * - additional diagnostics for ISBA
!!
!!    PURPOSE
!!    -------
!
!!**  METHOD
!!    ------
!!
!!    REFERENCE
!!    ---------
!!      
!!
!!    AUTHOR
!!    ------
!!     P. LeMoigne 
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!                     2008      New diag
!!------------------------------------------------------------------
!
!
!
USE MODD_PACK_ISBA,           ONLY : XP_LE
USE MODD_PACK_DIAG_ISBA,      ONLY : XP_RN, XP_H, XP_GFLUX,        &
                                     XP_LEG, XP_LEGI, XP_LEV,      &
                                     XP_LES, XP_LER, XP_LETR,      &
                                     XP_EVAP, XP_DRAIN, XP_RUNOFF, &
                                     XP_HORT, XP_MELT, XP_DRIP,    &
                                     XP_IFLOOD, XP_PFLOOD,         &
                                     XP_LE_FLOOD
                                     
USE MODD_DIAG_EVAP_ISBA_n,    ONLY : LSURF_EVAP_BUDGET, LSURF_BUDGETC,  &
                                     XLEG, XLEGI, XLEV, XLES,           &
                                     XLER, XLETR, XEVAP, XDRAIN,        &
                                     XRUNOFF, XHORT, XMELT, XDRIP,      &
                                     XRNC, XHC, XLEC, XGFLUXC,          &
                                     XLEGC, XLEGIC, XLEVC, XLESC,       &
                                     XLERC, XLETRC, XEVAPC,             &
                                     XDRAINC, XRUNOFFC, XHORTC,         &
                                     XMELTC, XDRIPC,                    &
                                     XIFLOOD, XIFLOODC,                 &
                                     XPFLOOD, XPFLOODC,                 &
                                     XLE_FLOOD, XLE_FLOODC
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
REAL,    INTENT(IN)               :: PTSTEP        ! time step
INTEGER, INTENT(IN)               :: KSIZE, KPATCH   
!
INTEGER, DIMENSION(:), INTENT(IN) :: KMASK
!
INTEGER :: JJ, JI
!
!*      0.2    declarations of local variables
!
!-------------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DIAG_EVAP_ISBA_N',0,ZHOOK_HANDLE)
IF (LSURF_EVAP_BUDGET) THEN
  DO JJ=1,KSIZE
     JI                     =  KMASK         (JJ)
     !
     XLEG     (JI, KPATCH)  =  XP_LEG        (JJ)
     XLEGI    (JI, KPATCH)  =  XP_LEGI       (JJ)
     XLEV     (JI, KPATCH)  =  XP_LEV        (JJ)
     XLES     (JI, KPATCH)  =  XP_LES        (JJ)
     XLER     (JI, KPATCH)  =  XP_LER        (JJ)
     XLETR    (JI, KPATCH)  =  XP_LETR       (JJ)
     XEVAP    (JI, KPATCH)  =  XP_EVAP       (JJ)
     XDRAIN   (JI, KPATCH)  =  XP_DRAIN      (JJ)
     XRUNOFF  (JI, KPATCH)  =  XP_RUNOFF     (JJ)
     XHORT    (JI, KPATCH)  =  XP_HORT       (JJ)
     XDRIP    (JI, KPATCH)  =  XP_DRIP       (JJ)
     XMELT    (JI, KPATCH)  =  XP_MELT       (JJ)
     XIFLOOD  (JI, KPATCH)  =  XP_IFLOOD     (JJ)
     XPFLOOD  (JI, KPATCH)  =  XP_PFLOOD     (JJ)
     XLE_FLOOD(JI, KPATCH)  =  XP_LE_FLOOD   (JJ)
     !
  END DO
END IF
!
IF (LSURF_BUDGETC) THEN
  DO JJ=1,KSIZE
     JI                          =  KMASK         (JJ)
     !
     XRNC      (JI, KPATCH)  =  XRNC      (JI, KPATCH) + XP_RN      (JJ) * PTSTEP
     XHC       (JI, KPATCH)  =  XHC       (JI, KPATCH) + XP_H       (JJ) * PTSTEP
     XLEC      (JI, KPATCH)  =  XLEC      (JI, KPATCH) + XP_LE      (JJ) * PTSTEP
     XGFLUXC   (JI, KPATCH)  =  XGFLUXC   (JI, KPATCH) + XP_GFLUX   (JJ) * PTSTEP
     XLEGC     (JI, KPATCH)  =  XLEGC     (JI, KPATCH) + XP_LEG     (JJ) * PTSTEP
     XLEGIC    (JI, KPATCH)  =  XLEGIC    (JI, KPATCH) + XP_LEGI    (JJ) * PTSTEP
     XLEVC     (JI, KPATCH)  =  XLEVC     (JI, KPATCH) + XP_LEV     (JJ) * PTSTEP
     XLESC     (JI, KPATCH)  =  XLESC     (JI, KPATCH) + XP_LES     (JJ) * PTSTEP
     XLERC     (JI, KPATCH)  =  XLERC     (JI, KPATCH) + XP_LER     (JJ) * PTSTEP
     XLETRC    (JI, KPATCH)  =  XLETRC    (JI, KPATCH) + XP_LETR    (JJ) * PTSTEP
     XEVAPC    (JI, KPATCH)  =  XEVAPC    (JI, KPATCH) + XP_EVAP    (JJ) * PTSTEP
     XDRAINC   (JI, KPATCH)  =  XDRAINC   (JI, KPATCH) + XP_DRAIN   (JJ) * PTSTEP
     XRUNOFFC  (JI, KPATCH)  =  XRUNOFFC  (JI, KPATCH) + XP_RUNOFF  (JJ) * PTSTEP
     XHORTC    (JI, KPATCH)  =  XHORTC    (JI, KPATCH) + XP_HORT    (JJ) * PTSTEP
     XDRIPC    (JI, KPATCH)  =  XDRIPC    (JI, KPATCH) + XP_DRIP    (JJ) * PTSTEP
     XMELTC    (JI, KPATCH)  =  XMELTC    (JI, KPATCH) + XP_MELT    (JJ) * PTSTEP
     XIFLOODC  (JI, KPATCH)  =  XIFLOODC  (JI, KPATCH) + XP_IFLOOD  (JJ) * PTSTEP
     XPFLOODC  (JI, KPATCH)  =  XPFLOODC  (JI, KPATCH) + XP_PFLOOD  (JJ) * PTSTEP
     XLE_FLOODC(JI, KPATCH)  =  XLE_FLOODC(JI, KPATCH) + XP_LE_FLOOD(JJ) * PTSTEP
     !
  END DO
END IF
!
!-------------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DIAG_EVAP_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_EVAP_ISBA_n
