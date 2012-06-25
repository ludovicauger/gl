!     #############################################################
      SUBROUTINE ALLOC_DIAG_SURF_ATM_n(KSW)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!    AUTHOR
!!    ------
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    01/2004
!!      Modified    01/2006 : sea flux parameterization.
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_n,     ONLY : XSEA
USE MODD_DATA_COVER_PAR, ONLY : NTILESFC
USE MODD_SURF_PAR,       ONLY : XUNDEF
USE MODD_DIAG_SURF_ATM_n,ONLY : XRN_TILE, XH_TILE, XLE_TILE, XGFLUX_TILE,         &
                                XRI_TILE, XCD_TILE, XCH_TILE, XCE_TILE,           &
                                XT2M_TILE, XQ2M_TILE, XHU2M_TILE,                 &
                                XZON10M_TILE, XMER10M_TILE,                       &
                                XZ0_TILE, XZ0H_TILE,                              &
                                XSWD_TILE, XSWU_TILE, XSWBD_TILE, XSWBU_TILE,     &
                                XLWD_TILE,XLWU_TILE, XFMU_TILE, XFMV_TILE,        &
                                XAVG_RN, XAVG_H, XAVG_LE, XAVG_GFLUX,             &
                                XAVG_RI, XAVG_CD, XAVG_CH, XAVG_CE,               &
                                XAVG_T2M, XAVG_Q2M, XAVG_HU2M,                    &
                                XAVG_ZON10M, XAVG_MER10M,                         &
                                XAVG_T2M_MIN_ZS,XAVG_Q2M_MIN_ZS,XAVG_HU2M_MIN_ZS, &
                                XPS,XRHOA,                                        &
                                XAVG_Z0, XAVG_Z0H, XDIAG_UREF, XDIAG_ZREF,        &
                                XAVG_SWD, XAVG_SWU, XAVG_LWD, XAVG_LWU,           &
                                XAVG_SWBD, XAVG_SWBU, XAVG_FMU, XAVG_FMV,         &
                                XSSO_FMU, XSSO_FMV                             

!
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
INTEGER,                 INTENT(IN) :: KSW    ! number of short-wave spectral bands
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!
! Initialization: Outputs to atmosphere over each tile:
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ALLOC_DIAG_SURF_ATM_N',0,ZHOOK_HANDLE)
ALLOCATE(XRI_TILE     (SIZE(XSEA),NTILESFC))
ALLOCATE(XCD_TILE     (SIZE(XSEA),NTILESFC))
ALLOCATE(XCH_TILE     (SIZE(XSEA),NTILESFC))
ALLOCATE(XCE_TILE     (SIZE(XSEA),NTILESFC))
ALLOCATE(XRN_TILE     (SIZE(XSEA),NTILESFC))
ALLOCATE(XH_TILE      (SIZE(XSEA),NTILESFC))
ALLOCATE(XLE_TILE     (SIZE(XSEA),NTILESFC))
ALLOCATE(XGFLUX_TILE  (SIZE(XSEA),NTILESFC))
ALLOCATE(XT2M_TILE    (SIZE(XSEA),NTILESFC))
ALLOCATE(XQ2M_TILE    (SIZE(XSEA),NTILESFC))
ALLOCATE(XHU2M_TILE   (SIZE(XSEA),NTILESFC))
ALLOCATE(XZON10M_TILE (SIZE(XSEA),NTILESFC))
ALLOCATE(XMER10M_TILE (SIZE(XSEA),NTILESFC))
ALLOCATE(XZ0_TILE     (SIZE(XSEA),NTILESFC))
ALLOCATE(XZ0H_TILE    (SIZE(XSEA),NTILESFC))
ALLOCATE(XSWD_TILE    (SIZE(XSEA),NTILESFC))
ALLOCATE(XSWU_TILE    (SIZE(XSEA),NTILESFC))
ALLOCATE(XLWD_TILE    (SIZE(XSEA),NTILESFC))
ALLOCATE(XLWU_TILE    (SIZE(XSEA),NTILESFC))
ALLOCATE(XSWBD_TILE   (SIZE(XSEA),NTILESFC,KSW))
ALLOCATE(XSWBU_TILE   (SIZE(XSEA),NTILESFC,KSW))
ALLOCATE(XFMU_TILE    (SIZE(XSEA),NTILESFC))
ALLOCATE(XFMV_TILE    (SIZE(XSEA),NTILESFC))
!
XRI_TILE      = XUNDEF
XCD_TILE      = XUNDEF
XCH_TILE      = XUNDEF
XCE_TILE      = XUNDEF
XRN_TILE      = XUNDEF
XH_TILE       = XUNDEF
XLE_TILE      = XUNDEF
XGFLUX_TILE   = XUNDEF
XT2M_TILE     = XUNDEF
XQ2M_TILE     = XUNDEF
XHU2M_TILE    = XUNDEF
XZON10M_TILE  = XUNDEF
XMER10M_TILE  = XUNDEF
XZ0_TILE      = XUNDEF
XZ0H_TILE     = XUNDEF
XSWD_TILE     = XUNDEF
XSWU_TILE     = XUNDEF
XLWD_TILE     = XUNDEF
XLWU_TILE     = XUNDEF
XSWBD_TILE    = XUNDEF
XSWBU_TILE    = XUNDEF
XFMU_TILE     = XUNDEF
XFMV_TILE     = XUNDEF
!
! Initialization: aggregated fields
!
ALLOCATE(XAVG_RI     (SIZE(XSEA)))
ALLOCATE(XAVG_CD     (SIZE(XSEA)))
ALLOCATE(XAVG_CH     (SIZE(XSEA)))
ALLOCATE(XAVG_CE     (SIZE(XSEA)))
ALLOCATE(XAVG_RN     (SIZE(XSEA)))
ALLOCATE(XAVG_H      (SIZE(XSEA)))
ALLOCATE(XAVG_LE     (SIZE(XSEA)))
ALLOCATE(XAVG_GFLUX  (SIZE(XSEA)))
ALLOCATE(XAVG_T2M    (SIZE(XSEA)))
ALLOCATE(XAVG_Q2M    (SIZE(XSEA)))
ALLOCATE(XAVG_HU2M   (SIZE(XSEA)))
ALLOCATE(XAVG_ZON10M (SIZE(XSEA)))
ALLOCATE(XAVG_MER10M (SIZE(XSEA)))
ALLOCATE(XAVG_T2M_MIN_ZS    (SIZE(XSEA)))
ALLOCATE(XAVG_Q2M_MIN_ZS    (SIZE(XSEA)))
ALLOCATE(XAVG_HU2M_MIN_ZS   (SIZE(XSEA)))
ALLOCATE(XPS                (SIZE(XSEA)))
ALLOCATE(XRHOA              (SIZE(XSEA)))
ALLOCATE(XAVG_Z0     (SIZE(XSEA)))
ALLOCATE(XAVG_Z0H    (SIZE(XSEA)))
ALLOCATE(XDIAG_UREF  (SIZE(XSEA)))
ALLOCATE(XDIAG_ZREF  (SIZE(XSEA)))
ALLOCATE(XAVG_SWD    (SIZE(XSEA)))
ALLOCATE(XAVG_SWU    (SIZE(XSEA)))
ALLOCATE(XAVG_LWD    (SIZE(XSEA)))
ALLOCATE(XAVG_LWU    (SIZE(XSEA)))
ALLOCATE(XAVG_SWBD   (SIZE(XSEA),KSW))
ALLOCATE(XAVG_SWBU   (SIZE(XSEA),KSW))
ALLOCATE(XAVG_FMU    (SIZE(XSEA)))
ALLOCATE(XAVG_FMV    (SIZE(XSEA)))
ALLOCATE(XSSO_FMU    (SIZE(XSEA)))
ALLOCATE(XSSO_FMV    (SIZE(XSEA)))

!
XAVG_RI      = XUNDEF
XAVG_CD      = XUNDEF
XAVG_CH      = XUNDEF
XAVG_CE      = XUNDEF
XAVG_RN      = XUNDEF
XAVG_H       = XUNDEF
XAVG_LE      = XUNDEF
XAVG_GFLUX   = XUNDEF
XAVG_T2M     = XUNDEF
XAVG_Q2M     = XUNDEF
XAVG_HU2M    = XUNDEF
XAVG_ZON10M  = XUNDEF
XAVG_MER10M  = XUNDEF
XAVG_T2M_MIN_ZS     = XUNDEF
XAVG_Q2M_MIN_ZS     = XUNDEF
XAVG_HU2M_MIN_ZS    = XUNDEF
XPS                 = XUNDEF
XRHOA               = XUNDEF
XAVG_Z0      = XUNDEF
XAVG_Z0H     = XUNDEF
XDIAG_UREF   = XUNDEF
XDIAG_ZREF   = XUNDEF
XAVG_SWD     = XUNDEF
XAVG_SWU     = XUNDEF
XAVG_LWD     = XUNDEF
XAVG_LWU     = XUNDEF
XAVG_SWBD    = XUNDEF
XAVG_SWBU    = XUNDEF
XAVG_FMU     = XUNDEF
XAVG_FMV     = XUNDEF
XSSO_FMU     = XUNDEF
XSSO_FMV     = XUNDEF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('ALLOC_DIAG_SURF_ATM_N',1,ZHOOK_HANDLE)
END SUBROUTINE ALLOC_DIAG_SURF_ATM_n
