!#################################
MODULE MODI_AVERAGE_DIAG_ISBA_n
USE PARKIND1, ONLY : JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!#################################
!
INTERFACE
!
       SUBROUTINE AVERAGE_DIAG_ISBA_n (PHW, PHT)
!
REAL, DIMENSION(:), INTENT(IN)       :: PHW    ! atmospheric level height for wind
REAL, DIMENSION(:), INTENT(IN)       :: PHT    ! atmospheric level height
!
END SUBROUTINE AVERAGE_DIAG_ISBA_n
!
END INTERFACE
!
END MODULE MODI_AVERAGE_DIAG_ISBA_n
      
!     #######################################
      SUBROUTINE AVERAGE_DIAG_ISBA_n(PHW,PHT)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################
!
!
!!****  *AVERAGE_DIAG_ISBA_n*  
!!
!!    PURPOSE
!!    -------
!      Average the diagnostics from all ISBA tiles
!     
!!**  METHOD
!!    ------
!
!!    EXTERNAL
!!    --------
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------ 
!!
!!      
!!    REFERENCE
!!    ---------
!!      
!!    AUTHOR
!!    ------
!!	S. Belair           * Meteo-France *
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/03/95 
!!      V.Masson    20/03/96  remove abnormal averages and average TS**4 instead
!!                            of TS
!!      (J.Stein)   27/03/96 use only H and LE in the soil scheme
!!      A. Boone    27/11/02 revised to output ALMA variables, and general applications
!-------------------------------------------------------------------------------
!
!*       0.     DECLARATIONS
!               ------------
!
!
USE MODD_SURF_PAR,    ONLY : XUNDEF
USE MODD_ISBA_n,      ONLY : XPATCH, NPATCH, XLE
USE MODD_DIAG_ISBA_n, ONLY : N2M, LSURF_BUDGET, LCOEF, LSURF_VARS,          &
                             XAVG_RN, XAVG_H, XAVG_LE, XAVG_GFLUX, XAVG_RI, &
                             XAVG_CD, XAVG_CH, XAVG_CE,                     &
                             XAVG_T2M, XAVG_Q2M, XAVG_HU2M,                 &
                             XAVG_ZON10M, XAVG_MER10M,                      &
                             XAVG_Z0, XAVG_Z0H, XAVG_Z0EFF, XAVG_QS,        &
                             XAVG_SWBD, XAVG_SWBU, XAVG_SWD, XAVG_SWU,      &
                             XAVG_LWD, XAVG_LWU, XAVG_FMU, XAVG_FMV,        &
                             XRN, XH, XGFLUX, XRI, XCD, XCH, XCE,           &
                             XT2M, XQ2M, XHU2M, XZON10M, XMER10M,           &
                             XZ0_WITH_SNOW, XZ0H_WITH_SNOW, XZ0EFF, XQS,    &
                             XSWBD, XSWBU, XSWD, XSWU, XLWD, XLWU,          &
                             XFMU, XFMV
!
!
IMPLICIT NONE
!
!*      0.1    declarations of arguments
!
!
REAL, DIMENSION(:), INTENT(IN)       :: PHW    ! atmospheric level height for wind
REAL, DIMENSION(:), INTENT(IN)       :: PHT    ! atmospheric level height
!
!
!*      0.2    declarations of local variables
!
INTEGER                              :: JPATCH ! tile loop counter
INTEGER                              :: JSWB   ! band loop counter
REAL, DIMENSION(:),   ALLOCATABLE    :: ZSUMPATCH
REAL, DIMENSION(:,:), ALLOCATABLE    :: ZWORK
!
!-------------------------------------------------------------------------------
!
!       0.     Initialization
!              --------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('AVERAGE_DIAG_ISBA_N',0,ZHOOK_HANDLE)
ALLOCATE(ZSUMPATCH(SIZE(XPATCH,1)))
ZSUMPATCH(:) = 0.
DO JPATCH=1,SIZE(XPATCH,2)
  ZSUMPATCH(:) = ZSUMPATCH(:) + XPATCH(:,JPATCH)
END DO
!
!       1.     Energy fluxes
!              -------------
!
IF (LSURF_BUDGET) THEN
  XAVG_RN(:)     = 0.
  XAVG_H (:)     = 0.
  XAVG_LE(:)     = 0.
  XAVG_GFLUX(:)  = 0.
  XAVG_SWD(:)    = 0.
  XAVG_SWU(:)    = 0.
  XAVG_LWD(:)    = 0.
  XAVG_LWU(:)    = 0.
  XAVG_FMU(:)    = 0.
  XAVG_FMV(:)    = 0.
  XAVG_SWBD(:,:) = 0.
  XAVG_SWBU(:,:) = 0.
  !
  DO JPATCH=1,SIZE(XPATCH,2)
    WHERE (ZSUMPATCH(:) > 0.)
!
! Net radiation
!
      XAVG_RN(:)  = XAVG_RN(:) +XPATCH(:,JPATCH) * XRN(:,JPATCH)
!
! Sensible heat flux
!
      XAVG_H (:)  = XAVG_H (:) +XPATCH(:,JPATCH) * XH (:,JPATCH)
!
! Latent heat flux
!
      XAVG_LE(:)  = XAVG_LE(:) +XPATCH(:,JPATCH) * XLE(:,JPATCH)
!
! Storage flux
!
      XAVG_GFLUX(:)  = XAVG_GFLUX(:) +XPATCH(:,JPATCH) * XGFLUX(:,JPATCH)
!
! Downwards SW radiation
!
      XAVG_SWD(:)  = XAVG_SWD(:) +XPATCH(:,JPATCH) * XSWD(:,JPATCH)
!
! Upwards SW radiation
!
      XAVG_SWU(:)  = XAVG_SWU(:) +XPATCH(:,JPATCH) * XSWU(:,JPATCH)
!
! Downwards LW radiation
!
      XAVG_LWD(:)  = XAVG_LWD(:) +XPATCH(:,JPATCH) * XLWD(:,JPATCH)
!
! Upwards LW radiation
!
      XAVG_LWU(:)  = XAVG_LWU(:) +XPATCH(:,JPATCH) * XLWU(:,JPATCH)
!
! Zonal wind stress
!
      XAVG_FMU(:)  = XAVG_FMU(:) +XPATCH(:,JPATCH) * XFMU(:,JPATCH)
!
! Meridian wind stress
!
      XAVG_FMV(:)  = XAVG_FMV(:) +XPATCH(:,JPATCH) * XFMV(:,JPATCH)
!
    END WHERE
  END DO
!
  DO JPATCH=1,SIZE(XPATCH,2)
    DO JSWB=1,SIZE(XSWBD,2)
      WHERE (ZSUMPATCH(:) > 0.)
!
! Downwards SW radiation for each spectral band
!
        XAVG_SWBD(:,JSWB)  = XAVG_SWBD(:,JSWB) +XPATCH(:,JPATCH) * XSWBD(:,JSWB,JPATCH)
!
! Upwards SW radiation for each spectral band
!
        XAVG_SWBU(:,JSWB)  = XAVG_SWBU(:,JSWB) +XPATCH(:,JPATCH) * XSWBU(:,JSWB,JPATCH)
!
      END WHERE
    END DO
  END DO
END IF
!
!
!       2.     2 meters parameters
!              -------------------
!
IF (N2M>=1) THEN
  XAVG_T2M(:)  = 0.
  XAVG_Q2M(:)  = 0.
  XAVG_HU2M(:)  = 0.
  XAVG_ZON10M(:)  = 0.
  XAVG_MER10M(:)  = 0.
  XAVG_RI(:)  = 0.
  !
  DO JPATCH=1,SIZE(XPATCH,2)
    WHERE (ZSUMPATCH(:) > 0.)
!
! 2 meters temperature
!
      XAVG_T2M(:)  = XAVG_T2M(:) + XPATCH(:,JPATCH) * XT2M(:,JPATCH)
!
! 2 meters humidity
!
      XAVG_Q2M(:)  = XAVG_Q2M(:) + XPATCH(:,JPATCH) * XQ2M(:,JPATCH)
!
! 2 meters relative humidity
!
      XAVG_HU2M(:)  = XAVG_HU2M(:) + XPATCH(:,JPATCH) * XHU2M(:,JPATCH)
!
! 10 meters wind
!
      XAVG_ZON10M(:)  = XAVG_ZON10M(:) + XPATCH(:,JPATCH) * XZON10M(:,JPATCH)
      XAVG_MER10M(:)  = XAVG_MER10M(:) + XPATCH(:,JPATCH) * XMER10M(:,JPATCH)
!
! Richardson number
!
      XAVG_RI(:)  = XAVG_RI(:) + XPATCH(:,JPATCH) * XRI(:,JPATCH)
!
    END WHERE
  END DO
END IF
!
!
!       3.     Transfer coefficients
!              ---------------------
!
IF (LCOEF) THEN
  !
  ALLOCATE(ZWORK(SIZE(XAVG_Z0),3))
  !
  XAVG_CD   (:) = 0.
  XAVG_CH   (:) = 0.
  XAVG_CE   (:) = 0.
  XAVG_Z0   (:) = 0.
  XAVG_Z0H  (:) = 0.
  XAVG_Z0EFF(:) = 0.
  ZWORK   (:,:) = 0.
  !
  DO JPATCH=1,SIZE(XPATCH,2)
    WHERE (ZSUMPATCH(:) > 0.)
!
      XAVG_CD(:)  = XAVG_CD(:) + XPATCH(:,JPATCH) * XCD(:,JPATCH)
!
      XAVG_CH(:)  = XAVG_CH(:) + XPATCH(:,JPATCH) * XCH(:,JPATCH)
!
      XAVG_CE(:)  = XAVG_CE(:) + XPATCH(:,JPATCH) * XCE(:,JPATCH)
!
             
      ZWORK(:,1)  = ZWORK(:,1) + XPATCH(:,JPATCH) * 1./(LOG(PHW(:)/XZ0_WITH_SNOW (:,JPATCH)))**2
!      
      ZWORK(:,2)  = ZWORK(:,2) + XPATCH(:,JPATCH) * 1./(LOG(PHT(:)/XZ0H_WITH_SNOW(:,JPATCH)))**2
!      
      ZWORK(:,3)  = ZWORK(:,3) + XPATCH(:,JPATCH) * 1./(LOG(PHW(:)/XZ0EFF        (:,JPATCH)))**2
!      
    END WHERE
  END DO
  !
  XAVG_Z0(:)    = PHW(:) *  EXP( - SQRT(1./ZWORK(:,1)) )
  !
  XAVG_Z0H(:)   = PHT(:) *  EXP( - SQRT(1./ZWORK(:,2)) )
  !
  XAVG_Z0EFF(:) = PHW(:) *  EXP( - SQRT(1./ZWORK(:,3)) )
  !
  DEALLOCATE(ZWORK)
END IF
!
IF (LSURF_VARS) THEN
  XAVG_QS(:)  = 0.
  !
  DO JPATCH=1,SIZE(XPATCH,2)
    WHERE (ZSUMPATCH(:) > 0.)
!
! specific humidity at surface
!
      XAVG_QS(:)  = XAVG_QS(:) + XPATCH(:,JPATCH) * XQS(:,JPATCH)
!
    END WHERE
  END DO
END IF
!
DEALLOCATE(ZSUMPATCH)
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('AVERAGE_DIAG_ISBA_N',1,ZHOOK_HANDLE)
END SUBROUTINE AVERAGE_DIAG_ISBA_n
