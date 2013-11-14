!     ######spl
      SUBROUTINE UNPACK_1D_2D_FROM4D(KM,P1D,P2D)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
USE MODD_SURF_PAR,   ONLY : XUNDEF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, DIMENSION(:),       INTENT(IN) :: KM
REAL, DIMENSION(:,:,:),   INTENT(IN) :: P1D
REAL, DIMENSION(:,:,:,:), INTENT(OUT):: P2D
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('UNPACK_1D_2D_FROM4D',0,ZHOOK_HANDLE)
ALLOCATE(Z1D(SIZE(P2D,1)*SIZE(P2D,2), SIZE(P2D,3), SIZE(P2D,4)))
!
Z1D(:,:,:) = XUNDEF

DO JI=1,SIZE(P1D)
  Z1D(KM(JI),:,:) = P1D(JI,:,:)
ENDDO
!
P2D(:,:,:,:)=RESHAPE(Z1D, (/ SIZE(P2D,1), SIZE(P2D,2), SIZE(P2D,3), SIZE(P2D,4) /) )
DEALLOCATE(Z1D)
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('UNPACK_1D_2D_FROM4D',1,ZHOOK_HANDLE)
END SUBROUTINE UNPACK_1D_2D_FROM4D
