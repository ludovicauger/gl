!     ######spl
      SUBROUTINE UNPACK_1D_2D_FROMI2D(KM,K1D,K2D)
!     ##############################################
!
!!****  *UNPACK_1D_2D* - put a 1D field into a 2D field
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
USE MODD_PARAMETERS,   ONLY : NUNDEF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, DIMENSION(:),   INTENT(IN) :: KM
INTEGER, DIMENSION(:),   INTENT(IN) :: K1D
INTEGER, DIMENSION(:,:), INTENT(OUT):: K2D
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
INTEGER, DIMENSION(:), ALLOCATABLE :: I1D ! 1D field reshaped into a vector
!
INTEGER :: JI ! loop counter
!
!-------------------------------------------------------------------------------
!
ALLOCATE(I1D(SIZE(K2D)))
!
I1D(:) = NUNDEF
!
DO JI=1,SIZE(K1D)
  I1D(KM(JI)) = K1D(JI) 
ENDDO
!
K2D=RESHAPE(I1D, (/ SIZE(K2D,1), SIZE(K2D,2) /) )
DEALLOCATE(I1D)
!-------------------------------------------------------------------------------
!
END SUBROUTINE UNPACK_1D_2D_FROMI2D
