!     #############################
      MODULE MODI_DEFAULT_TEB
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_TEB(HZ0H,PTSTEP,POUT_TSTEP)
!
!
CHARACTER(LEN=6),  INTENT(OUT) :: HZ0H       ! TEB option for z0h roof & road
REAL,              INTENT(OUT) :: PTSTEP     ! time step for run
REAL,              INTENT(OUT) :: POUT_TSTEP ! time step for writing
!
END SUBROUTINE DEFAULT_TEB
!
END INTERFACE
END MODULE MODI_DEFAULT_TEB
!
!     ########################################################################
      SUBROUTINE DEFAULT_TEB(HZ0H,PTSTEP,POUT_TSTEP)
!     ########################################################################
!
!!****  *DEFAULT_TEB* - routine to set default values for the configuration for TEB scheme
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
CHARACTER(LEN=6),  INTENT(OUT) :: HZ0H       ! TEB option for z0h roof & road
REAL,              INTENT(OUT) :: PTSTEP     ! time step for run
REAL,              INTENT(OUT) :: POUT_TSTEP ! time step for writing
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
HZ0H       = 'MASC95'
PTSTEP     = XUNDEF
POUT_TSTEP = XUNDEF
!
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_TEB
