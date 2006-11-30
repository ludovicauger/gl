!     ######spl
      SUBROUTINE PACK_2D_1D_FROMI2D(KM,K2D,K1D)
!     ##############################################
!
!!****  *PACK_2D_1D* - extract the defined data from a 2D field into a 1D field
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
!!      Original    21/01/03
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, DIMENSION(:),   INTENT(IN) :: KM
INTEGER, DIMENSION(:,:), INTENT(IN) :: K2D
INTEGER, DIMENSION(:),   INTENT(OUT):: K1D
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER, DIMENSION(:), ALLOCATABLE :: I1D ! 2D field reshaped into a vector
!
INTEGER :: JI ! loop counter
!
!-------------------------------------------------------------------------------
!
ALLOCATE(I1D(SIZE(K2D)))
I1D=RESHAPE(K2D, (/ SIZE(K2D) /) )
!
DO JI=1,SIZE(K1D,1)
  K1D(JI) = I1D(KM(JI)) 
ENDDO
!
DEALLOCATE(I1D)
!-------------------------------------------------------------------------------
!
END SUBROUTINE PACK_2D_1D_FROMI2D
