!     #######################
      MODULE MODI_DIAG_TEB_INIT_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################
INTERFACE
!
      SUBROUTINE DIAG_TEB_INIT_n(HPROGRAM,KLU,KSW)

INTEGER, INTENT(IN) :: KLU   ! size of arrays
INTEGER, INTENT(IN) :: KSW   ! spectral bands
CHARACTER(LEN=6), INTENT(IN):: HPROGRAM  ! program calling

END SUBROUTINE DIAG_TEB_INIT_n
!
END INTERFACE
END MODULE MODI_DIAG_TEB_INIT_n
!
!     #####################
      SUBROUTINE DIAG_TEB_INIT_n(HPROGRAM,KLU,KSW)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################
!
!!****  *DIAG_TEB_INIT_n* - routine to initialize TEB diagnostic variables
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
!!      Original    01/2004 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_PAR,   ONLY : XUNDEF
USE MODD_TEB_n,         ONLY : TTIME
USE MODD_TYPE_DATE_SURF
USE MODD_DIAG_TEB_n, ONLY : N2M, LSURF_BUDGET, LCOEF, LSURF_VARS, &
                            XRN, XH, XLE, XGFLUX, XRI,            &
                            XCD, XCH, XCE, XZ0, XZ0H,             &
                            XT2M, XQ2M, XHU2M,                    &
                            XZON10M, XMER10M, XQS,                &
                            XSWD, XSWU, XSWBD, XSWBU, XLWD, XLWU, &
                            XFMU, XFMV
!
USE MODD_DIAG_MISC_TEB_n,   ONLY : LSURF_MISC_BUDGET,LSURF_BUDGETC,         &
                                   LRESET_BUDGETC, TIME_BUDGETC,            &
                                   XQF_BLD, XQF_TOWN, XDQS_TOWN,            &
                                   XFLX_BLD,XTI_BLD_EQ,XQF_BLDWFR,          &
                                   XTI_BLDWFR,                              &
                                   XRN_ROAD, XH_ROAD, XLE_ROAD, XGFLUX_ROAD,&
                                   XRN_WALL, XH_WALL, XGFLUX_WALL,          &
                                   XRN_ROOF, XH_ROOF, XLE_ROOF, XGFLUX_ROOF,&
                                   XRUNOFF, XRUNOFFC
!
USE MODI_READ_SURF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, INTENT(IN) :: KLU   ! size of arrays
INTEGER, INTENT(IN) :: KSW   ! spectral bands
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
IF (LHOOK) CALL DR_HOOK('DIAG_TEB_INIT_N',0,ZHOOK_HANDLE)
IF (LSURF_BUDGET) THEN
  ALLOCATE(XRN     (KLU))
  ALLOCATE(XH      (KLU))
  ALLOCATE(XLE     (KLU))
  ALLOCATE(XGFLUX  (KLU))
  ALLOCATE(XSWD    (KLU))
  ALLOCATE(XSWU    (KLU))
  ALLOCATE(XSWBD   (KLU,KSW))
  ALLOCATE(XSWBU   (KLU,KSW))
  ALLOCATE(XLWD    (KLU))
  ALLOCATE(XLWU    (KLU))
  ALLOCATE(XFMU    (KLU))
  ALLOCATE(XFMV    (KLU))
  !
  XRN      = XUNDEF
  XH       = XUNDEF
  XLE      = XUNDEF
  XGFLUX   = XUNDEF
  XSWD     = XUNDEF
  XSWU     = XUNDEF
  XSWBD    = XUNDEF
  XSWBU    = XUNDEF
  XLWD     = XUNDEF
  XLWU     = XUNDEF
  XFMU     = XUNDEF
  XFMV     = XUNDEF
END IF
!
!* parameters at 2m
!
IF (N2M>=1) THEN
  ALLOCATE(XRI     (KLU))
  ALLOCATE(XT2M    (KLU))
  ALLOCATE(XQ2M    (KLU))
  ALLOCATE(XHU2M   (KLU))
  ALLOCATE(XZON10M (KLU))
  ALLOCATE(XMER10M (KLU))
  !
  XRI      = XUNDEF
  XT2M     = XUNDEF
  XQ2M     = XUNDEF
  XHU2M    = XUNDEF
  XZON10M  = XUNDEF
  XMER10M  = XUNDEF
END IF
!
!* miscellaneous fields
!
IF (LSURF_MISC_BUDGET) THEN
  ALLOCATE(XQF_BLD    (KLU))
  ALLOCATE(XQF_BLDWFR (KLU))
  ALLOCATE(XFLX_BLD   (KLU))
  ALLOCATE(XTI_BLD_EQ (KLU))
  ALLOCATE(XTI_BLDWFR (KLU))
  ALLOCATE(XQF_TOWN   (KLU))
  ALLOCATE(XDQS_TOWN  (KLU))
  ALLOCATE(XRN_ROAD     (KLU))
  ALLOCATE(XH_ROAD      (KLU))
  ALLOCATE(XLE_ROAD     (KLU))
  ALLOCATE(XGFLUX_ROAD  (KLU))
  ALLOCATE(XRN_WALL     (KLU))
  ALLOCATE(XH_WALL      (KLU))
  ALLOCATE(XGFLUX_WALL  (KLU))
  ALLOCATE(XRN_ROOF     (KLU))
  ALLOCATE(XH_ROOF      (KLU))
  ALLOCATE(XLE_ROOF     (KLU))
  ALLOCATE(XGFLUX_ROOF  (KLU))
  ALLOCATE(XRUNOFF  (KLU))
  !
  XQF_BLD     = XUNDEF
  XQF_BLDWFR  = XUNDEF
  XFLX_BLD    = XUNDEF
  XTI_BLD_EQ  = XUNDEF
  XTI_BLDWFR  = XUNDEF
  XQF_TOWN    = XUNDEF
  XDQS_TOWN   = XUNDEF
  XRN_ROAD      = XUNDEF
  XH_ROAD       = XUNDEF
  XLE_ROAD      = XUNDEF
  XGFLUX_ROAD   = XUNDEF
  XRN_WALL      = XUNDEF
  XH_WALL       = XUNDEF
  XGFLUX_WALL   = XUNDEF
  XRN_ROOF      = XUNDEF
  XH_ROOF       = XUNDEF
  XLE_ROOF      = XUNDEF
  XGFLUX_ROOF   = XUNDEF 
  XRUNOFF   = XUNDEF 
ENDIF
!
!* transfer coefficients
!
IF (LCOEF) THEN
  ALLOCATE(XCD     (KLU))
  ALLOCATE(XCH     (KLU))
  ALLOCATE(XCE     (KLU))
  ALLOCATE(XZ0     (KLU))
  ALLOCATE(XZ0H    (KLU))
  !
  XCD      = XUNDEF
  XCH      = XUNDEF
  XCE      = XUNDEF
  XZ0      = XUNDEF
  XZ0H     = XUNDEF
END IF
!
!
!* surface humidity
!
IF (LSURF_VARS) THEN
  ALLOCATE(XQS     (KLU))
  !
  XQS      = XUNDEF
END IF
!
!* surface cumulated energy budget
!
IF (LSURF_BUDGETC) THEN
  ALLOCATE(XRUNOFFC     (KLU))
  !
  YREC='BUDC_TWN'
  CALL READ_SURF(HPROGRAM,YREC,GSURF_BUDGETC,KRESP)
  !
  IF (.NOT. GSURF_BUDGETC) THEN
        XRUNOFFC = 0.
        TIME_BUDGETC = TTIME
  ELSEIF (GSURF_BUDGETC.AND.LRESET_BUDGETC) THEN
        XRUNOFFC = 0.
        TIME_BUDGETC = TTIME
  ELSE
        YREC='TIME_BUDCTWN'
        CALL READ_SURF(HPROGRAM,YREC,TIME_BUDGETC,KRESP)

        YREC='RUNOFFC_TWN'
        CALL READ_SURF(HPROGRAM,YREC,XRUNOFFC    ,KRESP)
  ENDIF
ENDIF    
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DIAG_TEB_INIT_N',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_TEB_INIT_n
