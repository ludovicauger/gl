!     #############################################################
      SUBROUTINE DEALLOC_DIAG_SURF_ATM_n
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
USE MODD_DIAG_SURF_ATM_n,ONLY : XRN_TILE, XH_TILE, XLE_TILE, XGFLUX_TILE,         &
                                XRI_TILE, XCD_TILE, XCH_TILE, XCE_TILE,           &
                                XT2M_TILE, XQ2M_TILE, XHU2M_TILE,                 &
                                XZON10M_TILE, XMER10M_TILE,                       &
                                XZ0_TILE, XZ0H_TILE,                              &
                                XAVG_RN, XAVG_H, XAVG_LE, XAVG_GFLUX,             &
                                XAVG_RI, XAVG_CD, XAVG_CH, XAVG_CE,               &
                                XAVG_T2M, XAVG_Q2M, XAVG_HU2M,                    &
                                XAVG_T2M_MIN_ZS,XAVG_Q2M_MIN_ZS,XAVG_HU2M_MIN_ZS, &
                                XPS,XRHOA,                                        &
                                XAVG_ZON10M, XAVG_MER10M,                         &
                                XAVG_Z0, XAVG_Z0H
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('DEALLOC_DIAG_SURF_ATM_N',0,ZHOOK_HANDLE)
DEALLOCATE(XRI_TILE     )
DEALLOCATE(XCD_TILE     )
DEALLOCATE(XCH_TILE     )
DEALLOCATE(XCE_TILE     )
DEALLOCATE(XZ0_TILE     )
DEALLOCATE(XZ0H_TILE    )
DEALLOCATE(XRN_TILE     )
DEALLOCATE(XH_TILE      )
DEALLOCATE(XLE_TILE     )
DEALLOCATE(XGFLUX_TILE  )
DEALLOCATE(XT2M_TILE    )
DEALLOCATE(XQ2M_TILE    )
DEALLOCATE(XHU2M_TILE   )
DEALLOCATE(XZON10M_TILE )
DEALLOCATE(XMER10M_TILE )
!
!
DEALLOCATE(XAVG_RI     )
DEALLOCATE(XAVG_CD     )
DEALLOCATE(XAVG_CH     )
DEALLOCATE(XAVG_CE     )
DEALLOCATE(XAVG_Z0     )
DEALLOCATE(XAVG_Z0H    )
DEALLOCATE(XAVG_RN     )
DEALLOCATE(XAVG_H      )
DEALLOCATE(XAVG_LE     )
DEALLOCATE(XAVG_GFLUX  )
DEALLOCATE(XAVG_T2M    )
DEALLOCATE(XAVG_Q2M    )
DEALLOCATE(XAVG_HU2M   )
DEALLOCATE(XAVG_ZON10M )
DEALLOCATE(XAVG_MER10M )
DEALLOCATE(XAVG_T2M_MIN_ZS    )
DEALLOCATE(XAVG_Q2M_MIN_ZS    )
DEALLOCATE(XAVG_HU2M_MIN_ZS   )
DEALLOCATE(XPS                )
DEALLOCATE(XRHOA              )
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('DEALLOC_DIAG_SURF_ATM_N',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOC_DIAG_SURF_ATM_n
