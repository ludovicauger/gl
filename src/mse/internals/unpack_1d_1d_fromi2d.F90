!     ######spl
      SUBROUTINE UNPACK_1D_1D_FROMI2D(KM,K1D,K2D)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##############################################
!
!!****  *UNPACK_1D_1D* - put a 1D field into a 2D field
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
USE MODD_SURF_PAR,   ONLY : NUNDEF
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER, DIMENSION(:),   INTENT(IN) :: KM
INTEGER, DIMENSION(:),   INTENT(IN) :: K1D
INTEGER, DIMENSION(:), INTENT(OUT):: K2D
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
IF (LHOOK) CALL DR_HOOK('UNPACK_1D_1D_FROMI2D',0,ZHOOK_HANDLE)
K2D(:) = NUNDEF
!
DO JI=1,SIZE(K1D)
  K2D(KM(JI)) = K1D(JI)
ENDDO
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('UNPACK_1D_1D_FROMI2D',1,ZHOOK_HANDLE)
END SUBROUTINE UNPACK_1D_1D_FROMI2D
