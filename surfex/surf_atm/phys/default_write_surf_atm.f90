!-----------------------------------------------------------------
!     #############################
      MODULE MODI_DEFAULT_WRITE_SURF_ATM
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_WRITE_SURF_ATM(ONOWRITE_COVERS, ONOWRITE_CANOPY, ONOWRITE_TEXFILE)
!
!
LOGICAL,           INTENT(OUT) :: ONOWRITE_COVERS  ! flag to desactivate writing of covers fields
LOGICAL,           INTENT(OUT) :: ONOWRITE_CANOPY  ! flag to desactivate writing of canopy fields
LOGICAL,           INTENT(OUT) :: ONOWRITE_TEXFILE ! flag to desactivate writing of tex file
!
END SUBROUTINE DEFAULT_WRITE_SURF_ATM
!
END INTERFACE
END MODULE MODI_DEFAULT_WRITE_SURF_ATM
!
!     ########################################################################
      SUBROUTINE DEFAULT_WRITE_SURF_ATM(ONOWRITE_COVERS, ONOWRITE_CANOPY, ONOWRITE_TEXFILE)
!     ########################################################################
!
!!****  *DEFAULT_WRITE_SURF_ATM* - routine to desactivate output writings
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
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
LOGICAL,           INTENT(OUT) :: ONOWRITE_COVERS  ! flag to desactivate writing of covers fields
LOGICAL,           INTENT(OUT) :: ONOWRITE_CANOPY  ! flag to desactivate writing of canopy fields
LOGICAL,           INTENT(OUT) :: ONOWRITE_TEXFILE ! flag to desactivate writing of tex file
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
ONOWRITE_COVERS  = .FALSE.
ONOWRITE_CANOPY  = .FALSE.
ONOWRITE_TEXFILE = .TRUE.
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_WRITE_SURF_ATM
