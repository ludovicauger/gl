!     ######spl
      SUBROUTINE PACK_1D_1D_FROM4D(KM,P2D,P1D)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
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
!!      S. Malardel   *Meteo France*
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
REAL, DIMENSION(:,:,:),   INTENT(IN) :: P2D
REAL, DIMENSION(:,:,:),   INTENT(OUT):: P1D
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
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PACK_1D_1D_FROM4D',0,ZHOOK_HANDLE)
DO JI=1,SIZE(P1D,1)
  P1D(JI,:,:) = P2D(KM(JI),:,:)
ENDDO
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PACK_1D_1D_FROM4D',1,ZHOOK_HANDLE)
END SUBROUTINE PACK_1D_1D_FROM4D
