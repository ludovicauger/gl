!     ######spl
      SUBROUTINE PACK_1D_1D_FROMI2D(KM,K2D,K1D)
!     ##############################################
!
!!****  *PACK_1D_1D* - mask data in 1D array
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
!!	S. Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    24/03/04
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
INTEGER, DIMENSION(:),   INTENT(IN) :: K2D
INTEGER, DIMENSION(:),   INTENT(OUT):: K1D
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
DO JI=1,SIZE(K1D,1)
  K1D(JI) = K2D(KM(JI)) 
ENDDO
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE PACK_1D_1D_FROMI2D
