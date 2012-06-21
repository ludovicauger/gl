!     ######spl
      SUBROUTINE UNPACK_1D_1D_FROM4D(KM,P1D,P2D)
!     ##############################################
!
!!****  *UNPACK_1D_2D* - extract the defined data from a 2D field into a 1D field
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
USE MODD_PARAMETERS,   ONLY : XUNDEF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, DIMENSION(:),       INTENT(IN) :: KM
REAL, DIMENSION(:,:,:),   INTENT(IN) :: P1D
REAL, DIMENSION(:,:,:), INTENT(OUT):: P2D
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
INTEGER :: JI ! loop counter
!
!-------------------------------------------------------------------------------
!
!
P2D(:,:,:) = XUNDEF

DO JI=1,SIZE(P1D)
  P2D(KM(JI),:,:) = P1D(JI,:,:)
ENDDO
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE UNPACK_1D_1D_FROM4D
