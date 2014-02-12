!===============================================================================
!> Linear interpolate between two points. Interpolated array also contains values
!! from the boundaries.
!
! AUTHOR
! Y. Batrak
!
! MODIFICATIONS
! Original  04/2014
!===============================================================================
SUBROUTINE LIN_SPACE( A, B, X, Y )
  USE YOMHOOK,    ONLY: LHOOK, DR_HOOK
  USE PARKIND1,   ONLY: JPRB
  IMPLICIT NONE
    REAL, INTENT( IN  ) :: A, &         !< Lower boundary value
                           B            !< Upper boundary value
    REAL, INTENT( IN  ) :: X( :       ) !< Grid
    REAL, INTENT( OUT ) :: Y( SIZE(X) ) !< Interpolated values in gridpoints
    
    REAL                :: K
    INTEGER             :: I, N
    
    REAL( KIND = JPRB ) :: ZHOOK_HANDLE
    
    IF( LHOOK ) CALL DR_HOOK( 'LIN_SPACE', 0, ZHOOK_HANDLE )

    N = SIZE( X )
    
    K = (B - A)/( X( N ) - X( 1 ) )
    
    DO I = 1, N
        Y( I ) = K*( X( I ) - X( 1 ) ) + A
    END DO
    
    IF( LHOOK ) CALL DR_HOOK( 'LIN_SPACE', 1, ZHOOK_HANDLE )
END SUBROUTINE LIN_SPACE
