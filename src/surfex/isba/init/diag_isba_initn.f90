!-----------------------------------------------------------------
!     #######################
      MODULE MODI_DIAG_ISBA_INIT_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################
INTERFACE
!
      SUBROUTINE DIAG_ISBA_INIT_n(HPROGRAM,KLU,KSW)

INTEGER, INTENT(IN)              :: KLU       ! size of arrays
INTEGER, INTENT(IN)              :: KSW       ! spectral bands
CHARACTER(LEN=6),    INTENT(IN)  :: HPROGRAM  ! program calling surf
END SUBROUTINE DIAG_ISBA_INIT_n
!
END INTERFACE
END MODULE MODI_DIAG_ISBA_INIT_n
!
!     #####################
      SUBROUTINE DIAG_ISBA_INIT_n(HPROGRAM,KLU,KSW)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################
!
!!****  *DIAG_ISBA_INIT_n* - routine to initialize ISBA-AGS diagnostic variables
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2003 
!!      modified    11/2003 by P. LeMoigne: surface cumulated energy budget
!!      modified    10/2004 by P. LeMoigne: surface miscellaneous fields
!!      B. Decharme    2008    New diag for water budget and allow to reset
!                               cumulatives variables at the beginning of a run
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_ISBA_n,         ONLY : NPATCH, TTIME, NGROUND_LAYER, LFLOOD, CHORT
USE MODD_TYPE_DATE_SURF
USE MODD_AGRI,           ONLY : LAGRIP
USE MODD_DIAG_ISBA_n,    ONLY : N2M, LSURF_BUDGET, LCOEF, LSURF_VARS,            &
                                XRN, XH, XGFLUX, XRI, XCD, XCH, XCE,             &
                                XT2M, XQ2M, XHU2M,                               &
                                XZON10M, XMER10M,                                &
                                XZ0_WITH_SNOW, XZ0H_WITH_SNOW, XZ0EFF, XQS,      &
                                XSWD, XSWU, XSWBD, XSWBU, XLWD, XLWU, XFMU, XFMV,&
                                XAVG_RN, XAVG_H, XAVG_LE,                        &
                                XAVG_GFLUX, XAVG_RI, XAVG_CD, XAVG_CH, XAVG_CE,  &
                                XAVG_T2M, XAVG_Q2M, XAVG_HU2M,                   &
                                XAVG_ZON10M, XAVG_MER10M,                        &
                                XAVG_Z0, XAVG_Z0H, XAVG_Z0EFF, XAVG_QS,          &
                                XAVG_SWD, XAVG_SWU, XAVG_SWBD, XAVG_SWBU,        &
                                XAVG_LWD, XAVG_LWU, XAVG_FMU, XAVG_FMV
!
USE MODD_DIAG_EVAP_ISBA_n, ONLY : TIME_BUDGETC, LSURF_EVAP_BUDGET, LSURF_BUDGETC,  &
                                  LRESET_BUDGETC,                                  &
                                  XRNC, XAVG_RNC, XHC, XAVG_HC,                    &
                                  XLEC, XAVG_LEC, XGFLUXC, XAVG_GFLUXC,            &
                                  XLEG, XLEGC, XAVG_LEG, XAVG_LEGC,                &
                                  XLEGI, XLEGIC, XAVG_LEGI, XAVG_LEGIC,            &
                                  XLEV, XLEVC, XAVG_LEV, XAVG_LEVC,                &
                                  XLES, XLESC, XAVG_LES, XAVG_LESC,                &
                                  XLER, XLERC, XAVG_LER, XAVG_LERC,                &
                                  XLETR, XLETRC, XAVG_LETR, XAVG_LETRC,            &
                                  XEVAP, XEVAPC, XAVG_EVAP, XAVG_EVAPC,            &
                                  XDRAIN, XDRAINC, XAVG_DRAIN, XAVG_DRAINC,        &
                                  XRUNOFF, XRUNOFFC, XAVG_RUNOFF, XAVG_RUNOFFC,    &
                                  XHORT, XHORTC, XAVG_HORT, XAVG_HORTC,            &
                                  XDRIP, XDRIPC, XAVG_DRIP, XAVG_DRIPC,            &
                                  XMELT, XMELTC, XAVG_MELT, XAVG_MELTC,            &
                                  XIFLOOD, XIFLOODC, XAVG_IFLOOD, XAVG_IFLOODC,    & 
                                  XPFLOOD, XPFLOODC, XAVG_PFLOOD, XAVG_PFLOODC,    &                                
                                  XLE_FLOOD, XLE_FLOODC, XAVG_LE_FLOOD,            &
                                  XAVG_LE_FLOODC
!                                  
USE MODD_DIAG_MISC_ISBA_n, ONLY : LSURF_MISC_BUDGET,                              &
                                  XHV,  XSWI, XTSWI, XTWSNOW, XTDSNOW,            &
                                  XPSNG,   XPSNV,   XPSN,                         &
                                  XAVG_HV, XAVG_SWI, XAVG_TSWI,                   &
                                  XAVG_TWSNOW, XAVG_TDSNOW, XAVG_PSNG,            &
                                  XAVG_PSNV, XAVG_PSN, XSEUIL,                    &
                                  XGPPD, XRDKD, XAVG_ALBT, XALBT,                 &
                                  XFFG, XFFV, XFF, XAVG_FFG, XAVG_FFV, XAVG_FF
!
USE MODI_READ_SURF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, INTENT(IN)         :: KLU       ! size of arrays
INTEGER, INTENT(IN)         :: KSW       ! spectral bands
CHARACTER(LEN=6), INTENT(IN):: HPROGRAM  ! program calling
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER           :: KRESP          ! KRESP  : return-code if a problem appears
CHARACTER(LEN=16) :: YREC           ! Name of the article to be read

LOGICAL           :: GSURF_BUDGETC  ! T if cumulative budgets are present in the file
!
!-------------------------------------------------------------------------------
!
!* surface energy budget
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DIAG_ISBA_INIT_N',0,ZHOOK_HANDLE)
IF (LSURF_BUDGET) THEN
  ALLOCATE(XAVG_RN           (KLU))
  ALLOCATE(XAVG_H            (KLU))
  ALLOCATE(XAVG_LE           (KLU))
  ALLOCATE(XAVG_GFLUX        (KLU))
  ALLOCATE(XAVG_SWD          (KLU))
  ALLOCATE(XAVG_SWU          (KLU))
  ALLOCATE(XAVG_SWBD         (KLU,KSW))
  ALLOCATE(XAVG_SWBU         (KLU,KSW))
  ALLOCATE(XAVG_LWD          (KLU))
  ALLOCATE(XAVG_LWU          (KLU))
  ALLOCATE(XAVG_FMU          (KLU))
  ALLOCATE(XAVG_FMV          (KLU))
  !
  XAVG_RN      = XUNDEF
  XAVG_H       = XUNDEF
  XAVG_LE      = XUNDEF
  XAVG_GFLUX   = XUNDEF
  XAVG_SWD     = XUNDEF
  XAVG_SWU     = XUNDEF
  XAVG_SWBD    = XUNDEF
  XAVG_SWBU    = XUNDEF
  XAVG_LWD     = XUNDEF
  XAVG_LWU     = XUNDEF
  XAVG_FMU     = XUNDEF
  XAVG_FMV     = XUNDEF
  !
  ALLOCATE(XRN       (KLU,NPATCH))
  ALLOCATE(XH        (KLU,NPATCH))
  ALLOCATE(XGFLUX    (KLU,NPATCH))
  ALLOCATE(XSWD      (KLU,NPATCH))
  ALLOCATE(XSWU      (KLU,NPATCH))
  ALLOCATE(XSWBD     (KLU,KSW,NPATCH))
  ALLOCATE(XSWBU     (KLU,KSW,NPATCH))
  ALLOCATE(XLWD      (KLU,NPATCH))
  ALLOCATE(XLWU      (KLU,NPATCH))
  ALLOCATE(XFMU      (KLU,NPATCH))
  ALLOCATE(XFMV      (KLU,NPATCH))
  !
  XRN      = XUNDEF
  XH       = XUNDEF
  XGFLUX   = XUNDEF
  XSWD     = XUNDEF
  XSWU     = XUNDEF
  XSWBD    = XUNDEF
  XSWBU    = XUNDEF
  XLWD     = XUNDEF
  XLWU     = XUNDEF
  XFMU     = XUNDEF
  XFMV     = XUNDEF
  !
END IF
!
!* detailed surface energy budget
!
IF (LSURF_EVAP_BUDGET) THEN
  ALLOCATE(XAVG_LEG    (KLU))
  ALLOCATE(XAVG_LEGI   (KLU))
  ALLOCATE(XAVG_LEV    (KLU))
  ALLOCATE(XAVG_LES    (KLU))
  ALLOCATE(XAVG_LER    (KLU))
  ALLOCATE(XAVG_LETR   (KLU))
  ALLOCATE(XAVG_EVAP   (KLU))
  ALLOCATE(XAVG_DRAIN  (KLU))
  ALLOCATE(XAVG_RUNOFF (KLU))
  ALLOCATE(XAVG_HORT   (KLU))
  ALLOCATE(XAVG_DRIP   (KLU))
  ALLOCATE(XAVG_MELT   (KLU))
  !
  XAVG_LEG     = XUNDEF
  XAVG_LEGI    = XUNDEF
  XAVG_LEV     = XUNDEF
  XAVG_LES     = XUNDEF
  XAVG_LER     = XUNDEF
  XAVG_LETR    = XUNDEF
  XAVG_EVAP    = XUNDEF
  XAVG_DRAIN   = XUNDEF
  XAVG_RUNOFF  = XUNDEF
  XAVG_HORT    = XUNDEF
  XAVG_DRIP    = XUNDEF
  XAVG_MELT    = XUNDEF
  !
  ALLOCATE(XAVG_IFLOOD (KLU))
  ALLOCATE(XAVG_PFLOOD (KLU))
  ALLOCATE(XAVG_LE_FLOOD (KLU))
  XAVG_IFLOOD = XUNDEF
  XAVG_PFLOOD = XUNDEF
  XAVG_LE_FLOOD = XUNDEF
  !
  ALLOCATE(XLEG    (KLU,NPATCH))
  ALLOCATE(XLEGI   (KLU,NPATCH))
  ALLOCATE(XLEV    (KLU,NPATCH))
  ALLOCATE(XLES    (KLU,NPATCH))
  ALLOCATE(XLER    (KLU,NPATCH))
  ALLOCATE(XLETR   (KLU,NPATCH))
  ALLOCATE(XEVAP   (KLU,NPATCH))
  ALLOCATE(XDRAIN  (KLU,NPATCH))
  ALLOCATE(XRUNOFF (KLU,NPATCH))
  ALLOCATE(XHORT   (KLU,NPATCH))
  ALLOCATE(XDRIP   (KLU,NPATCH))
  ALLOCATE(XMELT   (KLU,NPATCH))
  !
  XLEG           = XUNDEF 
  XLEGI          = XUNDEF
  XLEV           = XUNDEF
  XLES           = XUNDEF
  XLER           = XUNDEF
  XLETR          = XUNDEF
  XEVAP          = XUNDEF
  XDRAIN         = XUNDEF
  XRUNOFF        = XUNDEF
  XHORT          = XUNDEF
  XDRIP          = XUNDEF
  XMELT          = XUNDEF
  !
  ALLOCATE(XIFLOOD (KLU,NPATCH))
  ALLOCATE(XPFLOOD (KLU,NPATCH))
  ALLOCATE(XLE_FLOOD(KLU,NPATCH))
  XIFLOOD        = XUNDEF
  XPFLOOD        = XUNDEF
  XLE_FLOOD      = XUNDEF
  !
END IF
!
!* surface cumulated energy budget
!
IF (LSURF_BUDGETC) THEN
  ALLOCATE(XAVG_RNC     (KLU))
  ALLOCATE(XAVG_HC      (KLU))
  ALLOCATE(XAVG_LEC     (KLU))
  ALLOCATE(XAVG_GFLUXC  (KLU))
  ALLOCATE(XAVG_LEGC    (KLU))
  ALLOCATE(XAVG_LEGIC   (KLU))
  ALLOCATE(XAVG_LEVC    (KLU))
  ALLOCATE(XAVG_LESC    (KLU))
  ALLOCATE(XAVG_LERC    (KLU))
  ALLOCATE(XAVG_LETRC   (KLU))
  ALLOCATE(XAVG_EVAPC   (KLU))
  ALLOCATE(XAVG_DRAINC  (KLU))
  ALLOCATE(XAVG_RUNOFFC (KLU))
  ALLOCATE(XAVG_HORTC   (KLU))
  ALLOCATE(XAVG_DRIPC   (KLU))
  ALLOCATE(XAVG_MELTC   (KLU))
  !
  ALLOCATE(XRNC     (KLU,NPATCH))
  ALLOCATE(XHC      (KLU,NPATCH))
  ALLOCATE(XLEC     (KLU,NPATCH))
  ALLOCATE(XGFLUXC  (KLU,NPATCH))
  ALLOCATE(XLEGC    (KLU,NPATCH))
  ALLOCATE(XLEGIC   (KLU,NPATCH))
  ALLOCATE(XLEVC    (KLU,NPATCH))
  ALLOCATE(XLESC    (KLU,NPATCH))
  ALLOCATE(XLERC    (KLU,NPATCH))
  ALLOCATE(XLETRC   (KLU,NPATCH))
  ALLOCATE(XEVAPC   (KLU,NPATCH))
  ALLOCATE(XDRAINC  (KLU,NPATCH))
  ALLOCATE(XRUNOFFC (KLU,NPATCH))
  ALLOCATE(XHORTC   (KLU,NPATCH))
  ALLOCATE(XDRIPC   (KLU,NPATCH))
  ALLOCATE(XMELTC   (KLU,NPATCH))
  !
  ALLOCATE(XAVG_IFLOODC  (KLU))
  ALLOCATE(XAVG_PFLOODC  (KLU))
  ALLOCATE(XAVG_LE_FLOODC(KLU))
  ALLOCATE(XIFLOODC      (KLU,NPATCH))
  ALLOCATE(XPFLOODC      (KLU,NPATCH))
  ALLOCATE(XLE_FLOODC     (KLU,NPATCH))
  !
  YREC='BUDC'
  CALL READ_SURF(HPROGRAM,YREC,GSURF_BUDGETC,KRESP)
  !
  IF (.NOT. GSURF_BUDGETC) THEN
      XAVG_RNC     = 0.
      XAVG_HC      = 0.
      XAVG_LEC     = 0.
      XAVG_GFLUXC  = 0.
      XAVG_LEGC    = 0.
      XAVG_LEGIC   = 0.
      XAVG_LEVC    = 0.
      XAVG_LESC    = 0.
      XAVG_LERC    = 0.
      XAVG_LETRC   = 0.
      XAVG_EVAPC   = 0.
      XAVG_DRAINC  = 0.
      XAVG_RUNOFFC = 0.
      XAVG_HORTC   = 0.
      XAVG_DRIPC   = 0.
      XAVG_MELTC   = 0.
  !
      XRNC      = 0.
      XHC       = 0.
      XLEC      = 0.
      XGFLUXC   = 0.
      XLEGC     = 0. 
      XLEGIC    = 0.
      XLEVC     = 0.
      XLESC     = 0.
      XLERC     = 0.
      XLETRC    = 0.
      XEVAPC    = 0.
      XDRAINC   = 0.
      XRUNOFFC  = 0.
      XHORTC    = 0.
      XDRIPC    = 0.
      XMELTC    = 0.
      !
      XAVG_IFLOODC   = 0.
      XAVG_PFLOODC   = 0.
      XAVG_LE_FLOODC = 0.
      XIFLOODC       = 0.
      XPFLOODC       = 0.
      XLE_FLOODC     = 0.
      !
      TIME_BUDGETC = TTIME
  ELSEIF (GSURF_BUDGETC.AND.LRESET_BUDGETC) THEN
      XAVG_RNC     = 0.
      XAVG_HC      = 0.
      XAVG_LEC     = 0.
      XAVG_GFLUXC  = 0.
      XAVG_LEGC    = 0.
      XAVG_LEGIC   = 0.
      XAVG_LEVC    = 0.
      XAVG_LESC    = 0.
      XAVG_LERC    = 0.
      XAVG_LETRC   = 0.
      XAVG_EVAPC   = 0.
      XAVG_DRAINC  = 0.
      XAVG_RUNOFFC = 0.
      XAVG_HORTC   = 0.
      XAVG_DRIPC   = 0.
      XAVG_MELTC   = 0.
  !
      XRNC      = 0.
      XHC       = 0.
      XLEC      = 0.
      XGFLUXC   = 0.
      XLEGC     = 0. 
      XLEGIC    = 0.
      XLEVC     = 0.
      XLESC     = 0.
      XLERC     = 0.
      XLETRC    = 0.
      XEVAPC    = 0.
      XDRAINC   = 0.
      XRUNOFFC  = 0.
      XHORTC    = 0.
      XDRIPC    = 0.
      XMELTC    = 0.
      !
      XAVG_IFLOODC   = 0.
      XAVG_PFLOODC   = 0.
      XAVG_LE_FLOODC = 0.
      XIFLOODC       = 0.
      XPFLOODC       = 0.
      XLE_FLOODC     = 0.
      !
      TIME_BUDGETC = TTIME
  ELSE

      YREC='TIME_BUDC'
      CALL READ_SURF(HPROGRAM,YREC,TIME_BUDGETC,KRESP)

      YREC='RNC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_RNC    ,KRESP)
      YREC='HC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_HC     ,KRESP)
      YREC='LEC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEC    ,KRESP)
      YREC='GFLUXC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_GFLUXC ,KRESP)
      YREC='LEGC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEGC   ,KRESP)
      YREC='LEGIC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEGIC  ,KRESP)
      YREC='LEVC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEVC   ,KRESP)
      YREC='LESC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LESC   ,KRESP)
      YREC='LERC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LERC   ,KRESP)
      YREC='LETRC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LETRC  ,KRESP)
      YREC='EVAPC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_EVAPC  ,KRESP)
      YREC='DRAINC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_DRAINC ,KRESP)
      YREC='RUNOFFC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_RUNOFFC,KRESP)
      YREC='DRIVEGC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_DRIPC  ,KRESP)
      YREC='SNOMLTC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_MELTC,KRESP)
      !
      YREC='RNC'
      CALL READ_SURF(HPROGRAM,YREC,XRNC    ,KRESP)
      YREC='HC'
      CALL READ_SURF(HPROGRAM,YREC,XHC     ,KRESP)
      YREC='LEC'
      CALL READ_SURF(HPROGRAM,YREC,XLEC    ,KRESP)
      YREC='GFLUXC'
      CALL READ_SURF(HPROGRAM,YREC,XGFLUXC ,KRESP)
      YREC='LEGC'
      CALL READ_SURF(HPROGRAM,YREC,XLEGC   ,KRESP)
      YREC='LEGIC'
      CALL READ_SURF(HPROGRAM,YREC,XLEGIC  ,KRESP)
      YREC='LEVC'
      CALL READ_SURF(HPROGRAM,YREC,XLEVC   ,KRESP)
      YREC='LESC'
      CALL READ_SURF(HPROGRAM,YREC,XLESC   ,KRESP)
      YREC='LERC'
      CALL READ_SURF(HPROGRAM,YREC,XLERC   ,KRESP)
      YREC='LETRC'
      CALL READ_SURF(HPROGRAM,YREC,XLETRC  ,KRESP)
      YREC='EVAPC'
      CALL READ_SURF(HPROGRAM,YREC,XEVAPC  ,KRESP)
      YREC='DRAINC'
      CALL READ_SURF(HPROGRAM,YREC,XDRAINC ,KRESP)
      YREC='RUNOFFC'
      CALL READ_SURF(HPROGRAM,YREC,XRUNOFFC,KRESP)
      YREC='DRIVEGC'
      CALL READ_SURF(HPROGRAM,YREC,XDRIPC,KRESP)
      YREC='SNOMLTC'
      CALL READ_SURF(HPROGRAM,YREC,XMELTC,KRESP)
      !
      IF(CHORT=='SGH')THEN
        YREC='HORTONC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_HORTC,KRESP)
        YREC='HORTONC'
        CALL READ_SURF(HPROGRAM,YREC,XHORTC    ,KRESP)
      ELSE
        XAVG_HORTC = 0.0
        XHORTC     = 0.0
      ENDIF
      !
      IF(LFLOOD)THEN
        YREC='IFLOODC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_IFLOODC,KRESP)
        YREC='PFLOODC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_PFLOODC,KRESP)
        YREC='LEFC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_LE_FLOODC,KRESP)
        YREC='IFLOODC'
        CALL READ_SURF(HPROGRAM,YREC,XIFLOODC,KRESP)
        YREC='PFLOODC'
        CALL READ_SURF(HPROGRAM,YREC,XPFLOODC,KRESP)
        YREC='LEFC'
        CALL READ_SURF(HPROGRAM,YREC,XLE_FLOODC,KRESP)
      ELSE
        XAVG_IFLOODC   = 0.0
        XAVG_PFLOODC   = 0.0
        XAVG_LE_FLOODC = 0.0
        XIFLOODC       = 0.0
        XPFLOODC       = 0.0
        XLE_FLOODC     = 0.0
      ENDIF
      !
  ENDIF

ENDIF
!
!* parameters at 2m
!
IF (N2M>=1) THEN
  ALLOCATE(XAVG_RI           (KLU))
  ALLOCATE(XAVG_T2M          (KLU))
  ALLOCATE(XAVG_Q2M          (KLU))
  ALLOCATE(XAVG_HU2M         (KLU))
  ALLOCATE(XAVG_ZON10M       (KLU))
  ALLOCATE(XAVG_MER10M       (KLU))
  XAVG_RI      = XUNDEF
  XAVG_T2M     = XUNDEF
  XAVG_Q2M     = XUNDEF
  XAVG_HU2M    = XUNDEF
  XAVG_ZON10M  = XUNDEF
  XAVG_MER10M  = XUNDEF
  !
  ALLOCATE(XRI     (KLU,NPATCH))
  ALLOCATE(XT2M    (KLU,NPATCH))
  ALLOCATE(XQ2M    (KLU,NPATCH))
  ALLOCATE(XHU2M   (KLU,NPATCH))
  ALLOCATE(XZON10M (KLU,NPATCH))
  ALLOCATE(XMER10M (KLU,NPATCH))
  !
  XRI      = XUNDEF
  XT2M     = XUNDEF
  XQ2M     = XUNDEF
  XHU2M    = XUNDEF
  XZON10M  = XUNDEF
  XMER10M  = XUNDEF
END IF
!
!* miscellaneous surface fields
!
IF (LSURF_MISC_BUDGET) THEN
  ALLOCATE(XAVG_HV           (KLU))
  ALLOCATE(XAVG_PSNG         (KLU))
  ALLOCATE(XAVG_PSNV         (KLU))
  ALLOCATE(XAVG_PSN          (KLU))
  ALLOCATE(XAVG_ALBT         (KLU))
  !
  ALLOCATE(XAVG_FFG         (KLU))
  ALLOCATE(XAVG_FFV         (KLU))
  ALLOCATE(XAVG_FF          (KLU))
  !
  ALLOCATE(XAVG_SWI          (KLU,NGROUND_LAYER))
  ALLOCATE(XAVG_TSWI         (KLU,NGROUND_LAYER))
  !
  ALLOCATE(XAVG_TWSNOW       (KLU))
  ALLOCATE(XAVG_TDSNOW       (KLU))
  !
  XAVG_HV      = XUNDEF
  XAVG_SWI     = XUNDEF
  XAVG_TSWI    = XUNDEF
  XAVG_PSNG    = XUNDEF
  XAVG_PSNV    = XUNDEF
  XAVG_PSN     = XUNDEF
  XAVG_ALBT    = XUNDEF
  XAVG_FFG     = XUNDEF
  XAVG_FFV     = XUNDEF
  XAVG_FF      = XUNDEF
  XAVG_TWSNOW  = XUNDEF
  XAVG_TDSNOW  = XUNDEF
  !
  ALLOCATE(XHV     (KLU,NPATCH))
  ALLOCATE(XSWI    (KLU,NGROUND_LAYER,NPATCH))
  ALLOCATE(XTSWI   (KLU,NGROUND_LAYER,NPATCH))
  ALLOCATE(XTWSNOW (KLU,NPATCH))
  ALLOCATE(XTDSNOW (KLU,NPATCH))
  ALLOCATE(XPSNG   (KLU,NPATCH))
  ALLOCATE(XPSNV   (KLU,NPATCH))
  ALLOCATE(XPSN    (KLU,NPATCH))
  ALLOCATE(XGPPD   (KLU,NPATCH))
  ALLOCATE(XRDKD   (KLU,NPATCH))
  ALLOCATE(XALBT   (KLU,NPATCH))
  !
  ALLOCATE(XFFG   (KLU,NPATCH))
  ALLOCATE(XFFV   (KLU,NPATCH))
  ALLOCATE(XFF    (KLU,NPATCH))
  !
  XHV      = XUNDEF
  XSWI     = XUNDEF
  XTSWI    = XUNDEF
  XTWSNOW  = XUNDEF
  XTDSNOW  = XUNDEF
  XPSNG    = XUNDEF
  XPSNV    = XUNDEF
  XPSN     = XUNDEF
  XGPPD    = XUNDEF
  XRDKD    = XUNDEF
  XALBT    = XUNDEF
  XFFG     = XUNDEF
  XFFV     = XUNDEF
  XFF      = XUNDEF
  !
END IF
!
!* transfer coefficients
!
IF (LCOEF) THEN
  ALLOCATE(XAVG_CD   (KLU))
  ALLOCATE(XAVG_CH   (KLU))
  ALLOCATE(XAVG_CE   (KLU))
  ALLOCATE(XAVG_Z0   (KLU))
  ALLOCATE(XAVG_Z0H  (KLU))
  ALLOCATE(XAVG_Z0EFF(KLU))
  !
  XAVG_CD      = XUNDEF
  XAVG_CH      = XUNDEF
  XAVG_CE      = XUNDEF
  XAVG_Z0      = XUNDEF
  XAVG_Z0H     = XUNDEF
  XAVG_Z0EFF   = XUNDEF
  !
  ALLOCATE(XCD            (KLU,NPATCH))
  ALLOCATE(XCH            (KLU,NPATCH))
  ALLOCATE(XCE            (KLU,NPATCH))
  ALLOCATE(XZ0_WITH_SNOW  (KLU,NPATCH))
  ALLOCATE(XZ0H_WITH_SNOW (KLU,NPATCH))
  ALLOCATE(XZ0EFF         (KLU,NPATCH))
  !
  XCD            = XUNDEF
  XCH            = XUNDEF
  XCE            = XUNDEF
  XZ0_WITH_SNOW  = XUNDEF
  XZ0H_WITH_SNOW = XUNDEF
  XZ0EFF         = XUNDEF
END IF
!
!
!* surface humidity
!
IF (LSURF_VARS) THEN
  ALLOCATE(XAVG_QS   (KLU))
  !
  XAVG_QS      = XUNDEF
  !
  ALLOCATE(XQS            (KLU,NPATCH))
  !
  XQS            = XUNDEF
END IF
!
!* Irrigation threshold
!
IF (LAGRIP) THEN
  ALLOCATE(XSEUIL         (KLU,NPATCH))
  !
  XSEUIL         = XUNDEF
END IF
!
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DIAG_ISBA_INIT_N',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_ISBA_INIT_n
