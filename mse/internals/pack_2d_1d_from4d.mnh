!     ######spl
      SUBROUTINE PACK_2D_1D_FROM4D(KM,P2D,P1D)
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
REAL, DIMENSION(:,:,:,:), INTENT(IN) :: P2D
REAL, DIMENSION(:,:,:),   INTENT(OUT):: P1D
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
REAL, DIMENSION(:,:,:), ALLOCATABLE :: Z1D ! 3D field reshaped (3 first components)
!
INTEGER :: JI ! loop counter
!
!-------------------------------------------------------------------------------
!
ALLOCATE(Z1D(SIZE(P2D,1)*SIZE(P2D,2), SIZE(P2D,3), SIZE(P2D,4)))
Z1D(:,:,:)=RESHAPE(P2D, (/ SIZE(P2D,1)*SIZE(P2D,2), SIZE(P2D,3), SIZE(P2D,4) /) )
!
DO JI=1,SIZE(P1D,1)
  P1D(JI,:,:) = Z1D(KM(JI),:,:)
ENDDO
!
DEALLOCATE(Z1D)
!-------------------------------------------------------------------------------
!
END SUBROUTINE PACK_2D_1D_FROM4D
