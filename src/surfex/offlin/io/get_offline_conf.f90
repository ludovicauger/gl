!     ########################################
      SUBROUTINE GET_OFFLINE_CONF(PTSTEP_OUTPUT)
!     ########################################
!
!
!!****  *GET_OFFLINE_CONF* - routine to get some ISBA fields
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
!!	V. Masson   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    04/2008
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODN_IO_OFFLINE,     ONLY : XTSTEP_OUTPUT
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
REAL, INTENT(OUT) :: PTSTEP_OUTPUT ! time step of output time series
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!
!-------------------------------------------------------------------------------
PTSTEP_OUTPUT = XTSTEP_OUTPUT
!
!==============================================================================
!
END SUBROUTINE GET_OFFLINE_CONF
