!     #################################
      SUBROUTINE GET_SURF_UNDEF(PUNDEF)
!     #################################
!
!!****  *GET_SURF_UNDEF* - routine to get undefined value of SURFEX
!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    -------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	V. Masson    *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    10/2008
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
REAL, INTENT(OUT) :: PUNDEF
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
PUNDEF = XUNDEF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE GET_SURF_UNDEF
