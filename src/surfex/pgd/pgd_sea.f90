!     #######################
      MODULE MODI_PGD_SEA
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################
INTERFACE
      SUBROUTINE PGD_SEA(HPROGRAM)
!
!
CHARACTER(LEN=6),                INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
!
END SUBROUTINE PGD_SEA
!
END INTERFACE
END MODULE MODI_PGD_SEA
!
!     #############################################################
      SUBROUTINE PGD_SEA(HPROGRAM)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################################################
!
!!****  *PGD_SEA* - routine to choose initialization of sea scheme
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
!!      Original    03/2004
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_SURF_ATM_n, ONLY : CSEA
!
USE MODI_PGD_SEAFLUX
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
CHARACTER(LEN=6),                INTENT(IN)  :: HPROGRAM  ! program calling surf. schemes
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
!*       2.     Selection of surface scheme
!               ---------------------------
!
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('PGD_SEA',0,ZHOOK_HANDLE)
IF (CSEA=='NONE  ') THEN
  IF (LHOOK) CALL DR_HOOK('PGD_SEA',1,ZHOOK_HANDLE)
  RETURN
ELSE IF (CSEA=='FLUX  ') THEN
  IF (LHOOK) CALL DR_HOOK('PGD_SEA',1,ZHOOK_HANDLE)
  RETURN
ELSE IF (CSEA=='SEAFLX') THEN
  CALL PGD_SEAFLUX(HPROGRAM)
END IF
!
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('PGD_SEA',1,ZHOOK_HANDLE)
END SUBROUTINE PGD_SEA
