!     #############################
      MODULE MODI_DEFAULT_WATFLUX
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_WATFLUX(PTSTEP,POUT_TSTEP)
!
!
REAL,              INTENT(OUT) :: PTSTEP     ! time step for run
REAL,              INTENT(OUT) :: POUT_TSTEP ! time step for writing
!
END SUBROUTINE DEFAULT_WATFLUX
!
END INTERFACE
END MODULE MODI_DEFAULT_WATFLUX
!
!     ########################################################################
      SUBROUTINE DEFAULT_WATFLUX(PTSTEP,POUT_TSTEP)
!     ########################################################################
!
!!****  *DEFAULT_WATFLUX* - routine to set default values for the configuration for WATFLUX scheme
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
!!      Original    01/2004 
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
!
REAL,              INTENT(OUT) :: PTSTEP     ! time step for run
REAL,              INTENT(OUT) :: POUT_TSTEP ! time step for writing
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
PTSTEP     = XUNDEF
POUT_TSTEP = XUNDEF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_WATFLUX
