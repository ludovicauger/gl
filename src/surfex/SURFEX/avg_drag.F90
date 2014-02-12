!===============================================================================
!< New fromulation for the wind drag over partially ice-covered sea.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original 01/2015
SUBROUTINE AVG_DRAG( PZ0, PCD_SEA, PCDN_SEA, PCD_ICE, PCDN_ICE, PSIC, PCD, PCDN )
  USE YOMHOOK,    ONLY: LHOOK, DR_HOOK
  USE PARKIND1,   ONLY: JPRB
IMPLICIT NONE
REAL, DIMENSION(:), INTENT(IN) :: &
    PZ0,        &
    PCD_SEA,    &
    PCDN_SEA,   &
    PCD_ICE,    &
    PCDN_ICE,   &
    PSIC
REAL, DIMENSION(:), INTENT(OUT):: &
    PCD,        &
    PCDN


REAL, DIMENSION(SIZE(PCD_SEA)) :: &
    ZCD_DF

REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
IF( LHOOK ) CALL DR_HOOK( 'AVG_DRAG', 0, ZHOOK_HANDLE )

ZCD_DF(:) = 7.68E-3*(LOG(0.41/PZ0(:))/LOG(10.0/PZ0(:)))**2.0*(1.0 - PSIC(:))**1.0*PSIC(:)

PCDN  (:) = (1.-PSIC(:))*PCDN_SEA(:) + PSIC(:)*PCDN_ICE(:) + ZCD_DF
PCD   (:) = ((1.-PSIC(:))*PCD_SEA(:)/PCDN_SEA(:) + PSIC(:)*PCD_ICE(:)/PCDN_ICE(:))*PCDN(:)

IF( LHOOK ) CALL DR_HOOK( 'AVG_DRAG', 1, ZHOOK_HANDLE )
END SUBROUTINE AVG_DRAG