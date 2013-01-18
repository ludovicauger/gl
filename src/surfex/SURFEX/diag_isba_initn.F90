!     #########
      SUBROUTINE DIAG_ISBA_INIT_n(HPROGRAM,KLU,KSW)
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
!!      B. Decharme 06/2009    add patch budget switch 
!!      B. Decharme 08/2009    add cummulative diag
!!      A.L. Gibelin 04/2009 : Add respiration diagnostics
!!      A.L. Gibelin 05/2009 : Add carbon spinup
!!      A.L. Gibelin 07/2009 : Suppress RDK and transform GPP as a diagnostic
!!
!-------------------------------------------------------------------------------
!
!*       0.0    DECLARATIONS
!              ------------
!
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_ISBA_n,         ONLY : NPATCH, NGROUND_LAYER, LFLOOD, CHORT, LGLACIER,  &
                                LTR_ML, TSNOW, CISBA, XABC, CPHOTO
USE MODD_CH_ISBA_n,      ONLY : LCH_BIO_FLUX, NBEQ 
USE MODD_TYPE_DATE_SURF
USE MODD_AGRI,           ONLY : LAGRIP
USE MODD_DIAG_SURF_ATM_n,ONLY : LREAD_BUDGETC
USE MODD_DIAG_ISBA_n,    ONLY : N2M, LSURF_BUDGET, LCOEF, LSURF_VARS,            &
                                LPATCH_BUDGET,                                   &
                                XRN, XH, XGFLUX, XLEI, XRI, XCD, XCH, XCE,       &
                                XTS, XTSRAD, XT2M, XQ2M, XHU2M,                  &
                                XZON10M, XMER10M,                                &
                                XZ0_WITH_SNOW, XZ0H_WITH_SNOW, XZ0EFF, XQS,      &
                                XSWD, XSWU, XSWBD, XSWBU, XLWD, XLWU, XFMU, XFMV,&
                                XAVG_RN, XAVG_H, XAVG_LE, XAVG_LEI,              &
                                XAVG_GFLUX, XAVG_RI, XAVG_CD, XAVG_CH, XAVG_CE,  &
                                XAVG_T2M, XAVG_Q2M, XAVG_HU2M, XAVG_T2M_MIN,     &
                                XAVG_ZON10M, XAVG_MER10M, XAVG_T2M_MAX,          &
                                XAVG_Z0, XAVG_Z0H, XAVG_Z0EFF, XAVG_QS,          &
                                XAVG_SWD, XAVG_SWU, XAVG_SWBD, XAVG_SWBU,        &
                                XAVG_LWD, XAVG_LWU, XAVG_FMU, XAVG_FMV,          &
                                XSWDC, XSWUC, XLWDC, XLWUC, XFMUC, XFMVC,        &
                                XAVG_SWDC, XAVG_SWUC, XAVG_LWDC, XAVG_LWUC,      &
                                XAVG_FMUC, XAVG_FMVC, XAVG_TS, XAVG_TSRAD,       &
                                XAVG_HU2M_MIN, XAVG_HU2M_MAX, XWIND10M,          &
                                XAVG_WIND10M, XAVG_WIND10M_MAX  
!
USE MODD_DIAG_EVAP_ISBA_n, ONLY : LSURF_EVAP_BUDGET, LSURF_BUDGETC, LRESET_BUDGETC,&
                                  XRNC, XAVG_RNC, XHC, XAVG_HC,                    &
                                  XLEC, XAVG_LEC, XGFLUXC, XAVG_GFLUXC,            &
                                  XLEIC, XAVG_LEIC,                                &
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
                                  XIFLOOD, XIFLOODC, XAVG_IFLOOD, XAVG_IFLOODC,     &
                                  XPFLOOD, XPFLOODC, XAVG_PFLOOD, XAVG_PFLOODC,     &
                                  XLE_FLOOD, XLE_FLOODC, XAVG_LE_FLOOD,            &
                                  XAVG_LE_FLOODC, XLEI_FLOOD, XLEI_FLOODC,         &
                                  XAVG_LEI_FLOOD, XAVG_LEI_FLOODC,                 &
                                  XICEFLUXC, XAVG_ICEFLUXC,                        &
                                  XRRVEG, XRRVEGC, XAVG_RRVEG, XAVG_RRVEGC              
! 
USE MODD_DIAG_MISC_ISBA_n, ONLY : LSURF_MISC_BUDGET,                              &
                                  XHV,  XSWI, XTSWI, XTWSNOW, XTDSNOW, XTTSNOW,   &
                                  XDPSNG, XDPSNV, XDPSN,                          &
                                  XAVG_HV, XAVG_SWI, XAVG_TSWI,                   &
                                  XAVG_TWSNOW, XAVG_TDSNOW, XAVG_TTSNOW,          &
                                  XAVG_PSNG, XAVG_PSNV, XAVG_PSN, XSEUIL,         &
                                  XGPP, XRESP_AUTO, XRESP_ECO, XAVG_ALBT, XALBT,  &
                                  XSOIL_TSWI, XSOIL_TWG, XSOIL_TWGI,              &
                                  XDFFG, XDFFV, XDFF, XAVG_FFG, XAVG_FFV, XAVG_FF,&
                                  XSNOWLIQ, XSNOWTEMP, XDFSAT, XAVG_FSAT,         &
                                  XSURF_TSWI, XSURF_TWG, XSURF_TWGI,  XROOT_TSWI, &
                                  XROOT_TWG,  XROOT_TWGI, XDEEP_TSWI, XDEEP_TWG,  &
                                  XDEEP_TWGI, XFAPAR, XFAPIR, XDFAPARC, XDFAPIRC, &
                                  XFAPAR_BS, XFAPIR_BS, XDLAI_EFFC
!
USE MODD_GR_BIOG_n,        ONLY : XFISO, XFMONO, XIACAN
!
USE MODI_READ_SURF
!
!
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PARKIND1  ,ONLY : JPRB
!
IMPLICIT NONE
!
!*       0.01   Declarations of arguments
!              -------------------------
!
INTEGER, INTENT(IN)         :: KLU       ! size of arrays
INTEGER, INTENT(IN)         :: KSW       ! spectral bands
CHARACTER(LEN=6), INTENT(IN):: HPROGRAM  ! program calling
!
!*       0.02   Declarations of local variables
!              -------------------------------
!
INTEGER           :: IRESP          ! IRESP  : return-code if a problem appears
CHARACTER(LEN=16) :: YREC           ! Name of the article to be read
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!
!-------------------------------------------------------------------------------
!
!* surface energy budget
!
IF (LHOOK) CALL DR_HOOK('DIAG_ISBA_INIT_N',0,ZHOOK_HANDLE)
!
IF (LSURF_BUDGET) THEN
  ALLOCATE(XAVG_RN           (KLU))
  ALLOCATE(XAVG_H            (KLU))
  ALLOCATE(XAVG_LE           (KLU))
  ALLOCATE(XAVG_LEI          (KLU))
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
  XAVG_LEI     = XUNDEF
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
  ALLOCATE(XLEI      (KLU,NPATCH))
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
  XLEI     = XUNDEF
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
  ALLOCATE(XAVG_RRVEG  (KLU))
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
  XAVG_RRVEG   = XUNDEF
  XAVG_MELT    = XUNDEF
  !
  ALLOCATE(XAVG_IFLOOD (KLU))
  ALLOCATE(XAVG_PFLOOD (KLU))
  ALLOCATE(XAVG_LE_FLOOD (KLU))
  ALLOCATE(XAVG_LEI_FLOOD (KLU))
  XAVG_IFLOOD = XUNDEF
  XAVG_PFLOOD = XUNDEF
  XAVG_LE_FLOOD = XUNDEF
  XAVG_LEI_FLOOD = XUNDEF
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
  ALLOCATE(XRRVEG  (KLU,NPATCH))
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
  XRRVEG         = XUNDEF
  XMELT          = XUNDEF
  !
  ALLOCATE(XIFLOOD (KLU,NPATCH))
  ALLOCATE(XPFLOOD (KLU,NPATCH))
  ALLOCATE(XLE_FLOOD(KLU,NPATCH))
  ALLOCATE(XLEI_FLOOD(KLU,NPATCH))
  XIFLOOD        = XUNDEF
  XPFLOOD        = XUNDEF
  XLE_FLOOD      = XUNDEF
  XLEI_FLOOD     = XUNDEF
  !
END IF
!
!* surface cumulated energy budget
!
IF (LSURF_BUDGETC) THEN
  ALLOCATE(XAVG_RNC     (KLU))
  ALLOCATE(XAVG_HC      (KLU))
  ALLOCATE(XAVG_LEC     (KLU))
  ALLOCATE(XAVG_LEIC    (KLU))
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
  ALLOCATE(XAVG_RRVEGC  (KLU))
  ALLOCATE(XAVG_MELTC   (KLU))
  !
  ALLOCATE(XRNC     (KLU,NPATCH))
  ALLOCATE(XHC      (KLU,NPATCH))
  ALLOCATE(XLEC     (KLU,NPATCH))
  ALLOCATE(XLEIC    (KLU,NPATCH))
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
  ALLOCATE(XRRVEGC  (KLU,NPATCH))
  ALLOCATE(XMELTC   (KLU,NPATCH))
  !
  ALLOCATE(XAVG_IFLOODC  (KLU))
  ALLOCATE(XAVG_PFLOODC  (KLU))
  ALLOCATE(XAVG_LE_FLOODC(KLU))
  ALLOCATE(XAVG_LEI_FLOODC(KLU))
  ALLOCATE(XIFLOODC      (KLU,NPATCH))
  ALLOCATE(XPFLOODC      (KLU,NPATCH))
  ALLOCATE(XLE_FLOODC    (KLU,NPATCH))
  ALLOCATE(XLEI_FLOODC    (KLU,NPATCH))
  !
  ALLOCATE(XAVG_SWDC        (KLU))
  ALLOCATE(XAVG_SWUC        (KLU))
  ALLOCATE(XAVG_LWDC        (KLU))
  ALLOCATE(XAVG_LWUC        (KLU))
  ALLOCATE(XAVG_FMUC        (KLU))
  ALLOCATE(XAVG_FMVC        (KLU))
  ALLOCATE(XSWDC     (KLU,NPATCH))
  ALLOCATE(XSWUC     (KLU,NPATCH))
  ALLOCATE(XLWDC     (KLU,NPATCH))
  ALLOCATE(XLWUC     (KLU,NPATCH))
  ALLOCATE(XFMUC     (KLU,NPATCH))
  ALLOCATE(XFMVC     (KLU,NPATCH))
  !
  IF(LGLACIER)THEN
    ALLOCATE(XAVG_ICEFLUXC(KLU))
    ALLOCATE(XICEFLUXC(KLU,NPATCH))
  ENDIF
  !
  IF (.NOT. LREAD_BUDGETC) THEN
      XAVG_RNC     = 0.0
      XAVG_HC      = 0.0
      XAVG_LEC     = 0.0
      XAVG_LEIC    = 0.0
      XAVG_GFLUXC  = 0.0
      XAVG_LEGC    = 0.0
      XAVG_LEGIC   = 0.0
      XAVG_LEVC    = 0.0
      XAVG_LESC    = 0.0
      XAVG_LERC    = 0.0
      XAVG_LETRC   = 0.0
      XAVG_EVAPC   = 0.0
      XAVG_DRAINC  = 0.0
      XAVG_RUNOFFC = 0.0
      XAVG_HORTC   = 0.0
      XAVG_DRIPC   = 0.0
      XAVG_RRVEGC   = 0.0
      XAVG_MELTC   = 0.0
      !
      XRNC      = 0.0
      XHC       = 0.0
      XLEC      = 0.0
      XLEIC     = 0.0
      XGFLUXC   = 0.0
      XLEGC     = 0.0 
      XLEGIC    = 0.0
      XLEVC     = 0.0
      XLESC     = 0.0
      XLERC     = 0.0
      XLETRC    = 0.0
      XEVAPC    = 0.0
      XDRAINC   = 0.0
      XRUNOFFC  = 0.0
      XHORTC    = 0.0
      XDRIPC    = 0.0
      XRRVEGC   = 0.0
      XMELTC    = 0.0
      !
      XAVG_IFLOODC   = 0.0
      XAVG_PFLOODC   = 0.0
      XAVG_LE_FLOODC = 0.0
      XAVG_LEI_FLOODC = 0.0
      XIFLOODC       = 0.0
      XPFLOODC       = 0.0
      XLE_FLOODC     = 0.0
      XLEI_FLOODC     = 0.0
      !
      XAVG_SWDC     = 0.0
      XAVG_SWUC     = 0.0
      XAVG_LWDC     = 0.0
      XAVG_LWUC     = 0.0
      XAVG_FMUC     = 0.0
      XAVG_FMVC     = 0.0
      XSWDC     = 0.0
      XSWUC     = 0.0
      XLWDC     = 0.0
      XLWUC     = 0.0
      XFMUC     = 0.0
      XFMVC     = 0.0
      !
      IF(LGLACIER)THEN
         XAVG_ICEFLUXC = 0.0
         XICEFLUXC     = 0.0
      ENDIF
      !
  ELSEIF (LREAD_BUDGETC.AND.LRESET_BUDGETC) THEN
      XAVG_RNC     = 0.0
      XAVG_HC      = 0.0
      XAVG_LEC     = 0.0
      XAVG_LEIC    = 0.0
      XAVG_GFLUXC  = 0.0
      XAVG_LEGC    = 0.0
      XAVG_LEGIC   = 0.0
      XAVG_LEVC    = 0.0
      XAVG_LESC    = 0.0
      XAVG_LERC    = 0.0
      XAVG_LETRC   = 0.0
      XAVG_EVAPC   = 0.0
      XAVG_DRAINC  = 0.0
      XAVG_RUNOFFC = 0.0
      XAVG_HORTC   = 0.0
      XAVG_DRIPC   = 0.0
      XAVG_RRVEGC   = 0.0
      XAVG_MELTC   = 0.0
      !
      XRNC      = 0.0
      XHC       = 0.0
      XLEC      = 0.0
      XLEIC     = 0.0
      XGFLUXC   = 0.0
      XLEGC     = 0.0 
      XLEGIC    = 0.0
      XLEVC     = 0.0
      XLESC     = 0.0
      XLERC     = 0.0
      XLETRC    = 0.0
      XEVAPC    = 0.0
      XDRAINC   = 0.0
      XRUNOFFC  = 0.0
      XHORTC    = 0.0
      XDRIPC    = 0.0
      XRRVEGC   = 0.0
      XMELTC    = 0.0
      !
      XAVG_IFLOODC   = 0.0
      XAVG_PFLOODC   = 0.0
      XAVG_LE_FLOODC = 0.0
      XAVG_LEI_FLOODC = 0.0
      XIFLOODC       = 0.0
      XPFLOODC       = 0.0
      XLE_FLOODC     = 0.0
      XLEI_FLOODC     = 0.0
      !
      XAVG_SWDC     = 0.0
      XAVG_SWUC     = 0.0
      XAVG_LWDC     = 0.0
      XAVG_LWUC     = 0.0
      XAVG_FMUC     = 0.0
      XAVG_FMVC     = 0.0
      XSWDC     = 0.0
      XSWUC     = 0.0
      XLWDC     = 0.0
      XLWUC     = 0.0
      XFMUC     = 0.0
      XFMVC     = 0.0      
      !
      IF(LGLACIER)THEN
         XAVG_ICEFLUXC = 0.0
         XICEFLUXC     = 0.0
      ENDIF
      !
  ELSE
      YREC='RNC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_RNC    ,IRESP)
      YREC='HC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_HC     ,IRESP)
      YREC='LEC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEC    ,IRESP)
      YREC='LEIC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEIC   ,IRESP)      
      YREC='GFLUXC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_GFLUXC ,IRESP)
      YREC='LEGC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEGC   ,IRESP)
      YREC='LEGIC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEGIC  ,IRESP)
      YREC='LEVC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LEVC   ,IRESP)
      YREC='LESC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LESC   ,IRESP)
      YREC='LERC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LERC   ,IRESP)
      YREC='LETRC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LETRC  ,IRESP)
      YREC='EVAPC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_EVAPC  ,IRESP)
      YREC='DRAINC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_DRAINC ,IRESP)
      YREC='RUNOFFC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_RUNOFFC,IRESP)
      YREC='DRIVEGC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_DRIPC  ,IRESP)
      YREC='RRVEGC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_RRVEGC  ,IRESP)
      YREC='SNOMLTC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_MELTC,IRESP)
      !
      IF(CHORT=='SGH'.OR.CISBA=='DIF')THEN
        YREC='HORTONC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_HORTC,IRESP)
      ELSE
        XAVG_HORTC = 0.0
      ENDIF
      !
      IF(LFLOOD)THEN
        YREC='IFLOODC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_IFLOODC,IRESP)
        YREC='PFLOODC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_PFLOODC,IRESP)
        YREC='LEFC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_LE_FLOODC,IRESP)
        YREC='LEIFC_ISBA'
        CALL READ_SURF(HPROGRAM,YREC,XAVG_LEI_FLOODC,IRESP)
      ELSE
        XAVG_IFLOODC   = 0.0
        XAVG_PFLOODC   = 0.0
        XAVG_LE_FLOODC = 0.0
        XAVG_LEI_FLOODC = 0.0
      ENDIF
!      
      YREC='SWDC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_SWDC,IRESP)
      YREC='SWUC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_SWUC,IRESP)
      YREC='LWDC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LWDC,IRESP)
      YREC='LWUC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_LWUC,IRESP)
      YREC='FMUC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_FMUC,IRESP)
      YREC='FMVC_ISBA'
      CALL READ_SURF(HPROGRAM,YREC,XAVG_FMVC,IRESP)      
      !
      IF(LGLACIER)THEN
         YREC='ICE_FC_ISBA'         
         CALL READ_SURF(HPROGRAM,YREC,XAVG_ICEFLUXC,IRESP)      
      ENDIF
      !      
      IF(LPATCH_BUDGET)THEN
        !
        YREC='RNC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XRNC    ,IRESP)
        YREC='HC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XHC     ,IRESP)
        YREC='LEC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLEC    ,IRESP)
        YREC='LEIC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLEIC   ,IRESP)        
        YREC='GFLUXC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XGFLUXC ,IRESP)
        YREC='LEGC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLEGC   ,IRESP)
        YREC='LEGIC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLEGIC  ,IRESP)
        YREC='LEVC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLEVC   ,IRESP)
        YREC='LESC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLESC   ,IRESP)
        YREC='LERC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLERC   ,IRESP)
        YREC='LETRC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLETRC  ,IRESP)
        YREC='EVAPC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XEVAPC  ,IRESP)
        YREC='DRAINC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XDRAINC ,IRESP)
        YREC='RUNOFFC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XRUNOFFC,IRESP)
        YREC='DRIVEGC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XDRIPC,IRESP)
        YREC='RRVEGC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XRRVEGC,IRESP)
        YREC='SNOMLTC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XMELTC,IRESP)
        !
        YREC='SWDC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XSWDC,IRESP)
        YREC='SWUC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XSWUC,IRESP)
        YREC='LWDC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLWDC,IRESP)
        YREC='LWUC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XLWUC,IRESP)
        YREC='FMUC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XFMUC,IRESP)
        YREC='FMVC_PATCH'
        CALL READ_SURF(HPROGRAM,YREC,XFMVC,IRESP)
        !
        IF(LGLACIER)THEN
           YREC='ICE_FC_PATCH'         
           CALL READ_SURF(HPROGRAM,YREC,XICEFLUXC,IRESP)      
        ENDIF
        !
        IF(CHORT=='SGH'.OR.CISBA=='DIF')THEN
          YREC='HORTONC_PATCH'
          CALL READ_SURF(HPROGRAM,YREC,XHORTC    ,IRESP)
        ELSE
          XHORTC     = 0.0
        ENDIF
        !
        IF(LFLOOD)THEN
          YREC='IFLOODC_PATCH'
          CALL READ_SURF(HPROGRAM,YREC,XIFLOODC,IRESP)
          YREC='PFLOODC_PATCH'
          CALL READ_SURF(HPROGRAM,YREC,XPFLOODC,IRESP)
          YREC='LEFC_PATCH'
          CALL READ_SURF(HPROGRAM,YREC,XLE_FLOODC,IRESP)
          YREC='LEIFC_PATCH'
          CALL READ_SURF(HPROGRAM,YREC,XLEI_FLOODC,IRESP)
        ELSE
          XIFLOODC       = 0.0
          XPFLOODC       = 0.0
          XLE_FLOODC     = 0.0
          XLEI_FLOODC    = 0.0
        ENDIF
        !
      ELSE
        !
        XRNC      = 0.0
        XHC       = 0.0
        XLEC      = 0.0
        XLEIC     = 0.0
        XGFLUXC   = 0.0
        XLEGC     = 0.0 
        XLEGIC    = 0.0
        XLEVC     = 0.0
        XLESC     = 0.0
        XLERC     = 0.0
        XLETRC    = 0.0
        XEVAPC    = 0.0
        XDRAINC   = 0.0
        XRUNOFFC  = 0.0
        XHORTC    = 0.0
        XDRIPC    = 0.0
        XRRVEGC   = 0.0
        XMELTC    = 0.0
        !
        XIFLOODC       = 0.0
        XPFLOODC       = 0.0
        XLE_FLOODC     = 0.0
        XLEI_FLOODC    = 0.0
        !
        XSWDC     = 0.0
        XSWUC     = 0.0
        XLWDC     = 0.0
        XLWUC     = 0.0
        XFMUC     = 0.0
        XFMVC     = 0.0
        !
        IF(LGLACIER)THEN
           XICEFLUXC=0.0      
        ENDIF
        !        
      ENDIF
      !
  ENDIF

ENDIF
!
!* surface temperature and parameters at 2m
!
ALLOCATE(XTS    (KLU,NPATCH))
ALLOCATE(XAVG_TS(KLU))
XTS     = XUNDEF
XAVG_TS = XUNDEF
ALLOCATE(XTSRAD    (KLU,NPATCH))
ALLOCATE(XAVG_TSRAD(KLU))
XTSRAD     = XUNDEF
XAVG_TSRAD = XUNDEF

!
IF (N2M>=1) THEN
  ALLOCATE(XAVG_RI           (KLU))
  ALLOCATE(XAVG_T2M          (KLU))
  ALLOCATE(XAVG_T2M_MIN      (KLU))
  ALLOCATE(XAVG_T2M_MAX      (KLU))
  ALLOCATE(XAVG_Q2M          (KLU))
  ALLOCATE(XAVG_HU2M         (KLU))
  ALLOCATE(XAVG_HU2M_MIN     (KLU))
  ALLOCATE(XAVG_HU2M_MAX     (KLU))
  ALLOCATE(XAVG_ZON10M       (KLU))
  ALLOCATE(XAVG_MER10M       (KLU))
  ALLOCATE(XAVG_WIND10M      (KLU))
  ALLOCATE(XAVG_WIND10M_MAX  (KLU))
  XAVG_RI      = XUNDEF
  XAVG_T2M     = XUNDEF
  XAVG_T2M_MIN = XUNDEF
  XAVG_T2M_MAX = 0.0
  XAVG_Q2M     = XUNDEF
  XAVG_HU2M    = XUNDEF
  XAVG_HU2M_MIN= XUNDEF
  XAVG_HU2M_MAX= -XUNDEF
  XAVG_ZON10M  = XUNDEF
  XAVG_MER10M  = XUNDEF
  XAVG_WIND10M = XUNDEF
  XAVG_WIND10M_MAX = 0.0
  !
  ALLOCATE(XRI     (KLU,NPATCH))
  ALLOCATE(XT2M    (KLU,NPATCH))
  ALLOCATE(XQ2M    (KLU,NPATCH))
  ALLOCATE(XHU2M   (KLU,NPATCH))
  ALLOCATE(XZON10M (KLU,NPATCH))
  ALLOCATE(XMER10M (KLU,NPATCH))
  ALLOCATE(XWIND10M(KLU,NPATCH))
  !
  XRI      = XUNDEF
  XT2M     = XUNDEF
  XQ2M     = XUNDEF
  XHU2M    = XUNDEF
  XZON10M  = XUNDEF
  XMER10M  = XUNDEF
  XWIND10M = XUNDEF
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
  ALLOCATE(XAVG_FSAT        (KLU))  
  ALLOCATE(XAVG_FFG         (KLU))
  ALLOCATE(XAVG_FFV         (KLU))
  ALLOCATE(XAVG_FF          (KLU))
  !
  ALLOCATE(XSOIL_TSWI        (KLU))
  ALLOCATE(XSOIL_TWG         (KLU))
  ALLOCATE(XSOIL_TWGI        (KLU))
  ALLOCATE(XAVG_SWI          (KLU,NGROUND_LAYER))
  ALLOCATE(XAVG_TSWI         (KLU,NGROUND_LAYER))
  !
  ALLOCATE(XAVG_TWSNOW       (KLU))
  ALLOCATE(XAVG_TDSNOW       (KLU))
  ALLOCATE(XAVG_TTSNOW       (KLU))
  !
  XAVG_HV      = XUNDEF
  XAVG_SWI     = XUNDEF
  XAVG_TSWI    = XUNDEF
  XSOIL_TSWI   = XUNDEF
  XSOIL_TWG    = XUNDEF
  XSOIL_TWGI   = XUNDEF
  XAVG_PSNG    = XUNDEF
  XAVG_PSNV    = XUNDEF
  XAVG_PSN     = XUNDEF
  XAVG_ALBT    = XUNDEF
  XAVG_FSAT    = XUNDEF  
  XAVG_FFG     = XUNDEF
  XAVG_FFV     = XUNDEF
  XAVG_FF      = XUNDEF
  XAVG_TWSNOW  = XUNDEF
  XAVG_TDSNOW  = XUNDEF
  XAVG_TTSNOW  = XUNDEF
  !
  ALLOCATE(XHV     (KLU,NPATCH))
  ALLOCATE(XSWI    (KLU,NGROUND_LAYER,NPATCH))
  ALLOCATE(XTSWI   (KLU,NGROUND_LAYER,NPATCH))
  ALLOCATE(XTWSNOW (KLU,NPATCH))
  ALLOCATE(XTDSNOW (KLU,NPATCH))
  ALLOCATE(XTTSNOW (KLU,NPATCH))
  ALLOCATE(XDPSNG  (KLU,NPATCH))
  ALLOCATE(XDPSNV  (KLU,NPATCH))
  ALLOCATE(XDPSN   (KLU,NPATCH))
  ALLOCATE(XGPP    (KLU,NPATCH))
  ALLOCATE(XRESP_AUTO  (KLU,NPATCH))
  ALLOCATE(XRESP_ECO   (KLU,NPATCH))
  ALLOCATE(XALBT   (KLU,NPATCH))
  !
  ALLOCATE(XDFSAT  (KLU,NPATCH))
  ALLOCATE(XDFFG   (KLU,NPATCH))
  ALLOCATE(XDFFV   (KLU,NPATCH))
  ALLOCATE(XDFF    (KLU,NPATCH))
  !
  ALLOCATE(XSNOWLIQ  (KLU,TSNOW%NLAYER,NPATCH))
  ALLOCATE(XSNOWTEMP (KLU,TSNOW%NLAYER,NPATCH))
  !
  XHV      = XUNDEF
  XSWI     = XUNDEF
  XTSWI    = XUNDEF
  XTWSNOW  = XUNDEF
  XTDSNOW  = XUNDEF
  XTTSNOW  = XUNDEF
  XDPSNG   = XUNDEF
  XDPSNV   = XUNDEF
  XDPSN    = XUNDEF
  XGPP     = 0.0
  XRESP_AUTO   = 0.0
  XRESP_ECO    = 0.0
  XALBT    = XUNDEF
  XDFSAT   = XUNDEF  
  XDFFG    = XUNDEF
  XDFFV    = XUNDEF
  XDFF     = XUNDEF
  XSNOWLIQ = XUNDEF
  XSNOWTEMP= XUNDEF
  !
  IF(CISBA=='DIF')THEN
    ALLOCATE(XSURF_TSWI(KLU))
    ALLOCATE(XSURF_TWG (KLU))
    ALLOCATE(XSURF_TWGI(KLU))
    ALLOCATE(XROOT_TSWI(KLU))
    ALLOCATE(XROOT_TWG (KLU))
    ALLOCATE(XROOT_TWGI(KLU))
    ALLOCATE(XDEEP_TSWI(KLU))
    ALLOCATE(XDEEP_TWG (KLU))
    ALLOCATE(XDEEP_TWGI(KLU))
    XSURF_TSWI = XUNDEF
    XSURF_TWG  = XUNDEF
    XSURF_TWGI = XUNDEF
    XROOT_TSWI = XUNDEF
    XROOT_TWG  = XUNDEF
    XROOT_TWGI = XUNDEF
    XDEEP_TSWI = XUNDEF
    XDEEP_TWG  = XUNDEF
    XDEEP_TWGI = XUNDEF
  ENDIF  
  !
  IF (LTR_ML) THEN
    ALLOCATE (XFAPAR      (KLU, NPATCH))
    ALLOCATE (XFAPIR      (KLU, NPATCH))
    ALLOCATE (XFAPAR_BS   (KLU, NPATCH))
    ALLOCATE (XFAPIR_BS   (KLU, NPATCH))
    ALLOCATE (XDFAPARC    (KLU, NPATCH))
    ALLOCATE (XDFAPIRC    (KLU, NPATCH))
    ALLOCATE (XDLAI_EFFC  (KLU, NPATCH))
    !
    XFAPAR      = XUNDEF
    XFAPIR      = XUNDEF
    XFAPAR_BS   = XUNDEF
    XFAPIR_BS   = XUNDEF
    XDFAPARC    = 0.
    XDFAPIRC    = 0.
    XDLAI_EFFC  = 0.
  ENDIF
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
!* Chemical fluxes
IF (NBEQ>0 .AND. LCH_BIO_FLUX) THEN
  ALLOCATE(XFISO(KLU))
  ALLOCATE(XFMONO(KLU))
  !
  XFISO         = XUNDEF
  XFMONO        = XUNDEF
ENDIF
!
IF (CPHOTO/='NON') THEN
  ALLOCATE(XIACAN(KLU,SIZE(XABC),NPATCH))
  !
  XIACAN        = XUNDEF
  !
ENDIF
!
IF (LHOOK) CALL DR_HOOK('DIAG_ISBA_INIT_N',1,ZHOOK_HANDLE)
!-------------------------------------------------------------------------------
!
END SUBROUTINE DIAG_ISBA_INIT_n
