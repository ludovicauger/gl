!-----------------------------------------------------------------
!     #############################
      MODULE MODI_FLAG_UPDATE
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
LNOWRITE_COVERS = ONOWRITE_COVERS
LNOWRITE_CANOPY = ONOWRITE_CANOPY
!-------------------------------------------------------------------------------
!
END SUBROUTINE FLAG_UPDATE
