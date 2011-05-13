!-----------------------------------------------------------------
!     #############################
      MODULE MODI_FLAG_UPDATE
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #############################
INTERFACE
      SUBROUTINE FLAG_UPDATE(ONOWRITE_COVERS, ONOWRITE_CANOPY)
!
!
LOGICAL, INTENT(IN) :: ONOWRITE_COVERS ! flag to (des)activate writing of covers fields
LOGICAL, INTENT(IN) :: ONOWRITE_CANOPY ! flag to (des)activate writing of canopy fields
!
END SUBROUTINE FLAG_UPDATE
!
END INTERFACE
END MODULE MODI_FLAG_UPDATE
!
!     ########################################################################
      SUBROUTINE FLAG_UPDATE(ONOWRITE_COVERS, ONOWRITE_CANOPY)
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ########################################################################
!
!!****  *FLAG_UPDATE* - routine to modify selection of output fields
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
!!	P. Le Moigne   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2008 
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODD_WRITE_SURF_ATM, ONLY : LNOWRITE_COVERS, LNOWRITE_CANOPY
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
LOGICAL, INTENT(IN) :: ONOWRITE_COVERS ! flag to (des)activate writing of covers fields
LOGICAL, INTENT(IN) :: ONOWRITE_CANOPY ! flag to (des)activate writing of canopy fields
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('FLAG_UPDATE',0,ZHOOK_HANDLE)
LNOWRITE_COVERS = ONOWRITE_COVERS
LNOWRITE_CANOPY = ONOWRITE_CANOPY
!-------------------------------------------------------------------------------
!
IF (LHOOK) CALL DR_HOOK('FLAG_UPDATE',1,ZHOOK_HANDLE)
END SUBROUTINE FLAG_UPDATE
