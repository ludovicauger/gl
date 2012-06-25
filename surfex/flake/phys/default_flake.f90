!     #############################
      MODULE MODI_DEFAULT_FLAKE
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_FLAKE(PTSTEP,POUT_TSTEP,OSEDIMENTS,HFLAKE_SNOW, &
      OWATFLX )
!
!
REAL,              INTENT(OUT) :: PTSTEP     ! time step for run
REAL,              INTENT(OUT) :: POUT_TSTEP ! time step for writing
!
LOGICAL,          INTENT(OUT) :: OSEDIMENTS 
LOGICAL,          INTENT(OUT) :: OWATFLX 
CHARACTER(LEN=6), INTENT(OUT) :: HFLAKE_SNOW 
!
!
END SUBROUTINE DEFAULT_FLAKE
!
END INTERFACE
END MODULE MODI_DEFAULT_FLAKE
!
!     ########################################################################
      SUBROUTINE DEFAULT_FLAKE(PTSTEP,POUT_TSTEP,OSEDIMENTS,HFLAKE_SNOW, &
      OWATFLX)
!     ########################################################################
!
!!****  *DEFAULT_FLAKE* - routine to set default values for the configuration for FLAKE scheme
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
LOGICAL,          INTENT(OUT) :: OSEDIMENTS 
LOGICAL,          INTENT(OUT) :: OWATFLX 
CHARACTER(LEN=6), INTENT(OUT) :: HFLAKE_SNOW 
!
!
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
!
PTSTEP     = XUNDEF
POUT_TSTEP = XUNDEF
!
OSEDIMENTS  = .TRUE.
HFLAKE_SNOW = "NON"
OWATFLX = .FALSE.
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_FLAKE
