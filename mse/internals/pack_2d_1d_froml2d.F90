!     ######spl
      SUBROUTINE PACK_2D_1D_FROML2D(KM,O2D,O1D)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!!      V. Masson   *Meteo France*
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
LOGICAL, DIMENSION(:,:), INTENT(IN) :: O2D
LOGICAL, DIMENSION(:),   INTENT(OUT):: O1D
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
LOGICAL, DIMENSION(:), ALLOCATABLE :: G1D ! 2D field reshaped into a vector
!
INTEGER :: JI ! loop counter
!
!-------------------------------------------------------------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PACK_2D_1D_FROML2D',0,ZHOOK_HANDLE)
ALLOCATE(G1D(SIZE(O2D)))
G1D=RESHAPE(O2D, (/ SIZE(O2D) /) )
!
DO JI=1,SIZE(O1D,1)
  O1D(JI) = G1D(KM(JI))
ENDDO
!
DEALLOCATE(G1D)
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PACK_2D_1D_FROML2D',1,ZHOOK_HANDLE)
END SUBROUTINE PACK_2D_1D_FROML2D
