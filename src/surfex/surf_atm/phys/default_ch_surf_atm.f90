!-----------------------------------------------------------------
!     #############################
      MODULE MODI_DEFAULT_CH_SURF_ATM
!     #############################
INTERFACE
      SUBROUTINE DEFAULT_CH_SURF_ATM(HCHEM_SURF_FILE,OSURF_EMIS)
!
!
CHARACTER(LEN=28),        INTENT(OUT) :: HCHEM_SURF_FILE
LOGICAL,                  INTENT(OUT) :: OSURF_EMIS
!
END SUBROUTINE DEFAULT_CH_SURF_ATM
!
END INTERFACE
END MODULE MODI_DEFAULT_CH_SURF_ATM
!
!     ########################################################################
      SUBROUTINE DEFAULT_CH_SURF_ATM(HCHEM_SURF_FILE,OSURF_EMIS)
!     ########################################################################
!
!!****  *DEFAULT_CH_SURF_ATM* - routine to set default values for the choice of surface schemes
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
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
!
CHARACTER(LEN=28),        INTENT(OUT) :: HCHEM_SURF_FILE
LOGICAL,                  INTENT(OUT) :: OSURF_EMIS
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
!-------------------------------------------------------------------------------
HCHEM_SURF_FILE = '                            '
OSURF_EMIS = .FALSE.
!-------------------------------------------------------------------------------
!
END SUBROUTINE DEFAULT_CH_SURF_ATM
