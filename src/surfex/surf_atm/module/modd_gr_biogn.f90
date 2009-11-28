!     #####################
      MODULE MODD_GR_BIOG_n
!     ######################
!
!!
!!!!****  *MODD_GR_BIOG_n* - Declaration of variables for biogenic emissions 
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!    AUTHOR
!!    ------
!!      F. Solmon  *LA*
!!
!!    MODIFICATIONS
!!    -------------
!!    P. Tulet  30/07/03 externalisation of biogenics fluxes
!!     
!*       0.   DECLARATIONS
!             ----------
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE GR_BIOG_t
!
!
!
!* Emission potential for isoprene and monoterpenes 
  REAL, DIMENSION(:), POINTER :: XISOPOT 
  REAL, DIMENSION(:), POINTER :: XMONOPOT 
!
!* Radiation at different level(cf Gauss) in the canopy
  REAL, DIMENSION(:), POINTER :: XP_IACAN !pack radiation
  REAL, DIMENSION(:,:,:),POINTER ::XIACAN ! PAR at 3 gauss level for each patch
!
!* XFISO  = isoprene emission flux (ppp.m.s-1)
!  XFMONO = monoterpenes emission flux (ppp m s-1)
  REAL, DIMENSION(:), POINTER :: XFISO, XFMONO
!
!
END TYPE GR_BIOG_t

TYPE(GR_BIOG_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: GR_BIOG_MODEL

REAL, DIMENSION(:), POINTER :: XISOPOT=>NULL()
REAL, DIMENSION(:), POINTER :: XMONOPOT=>NULL()
REAL, DIMENSION(:), POINTER :: XP_IACAN=>NULL()
REAL, DIMENSION(:,:,:),POINTER :: XIACAN=>NULL()
REAL, DIMENSION(:), POINTER :: XFISO=>NULL(), XFMONO=>NULL()

CONTAINS

SUBROUTINE GR_BIOG_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
GR_BIOG_MODEL(KFROM)%XISOPOT=>XISOPOT
GR_BIOG_MODEL(KFROM)%XMONOPOT=>XMONOPOT
GR_BIOG_MODEL(KFROM)%XP_IACAN=>XP_IACAN
GR_BIOG_MODEL(KFROM)%XIACAN=>XIACAN
GR_BIOG_MODEL(KFROM)%XFISO=>XFISO
GR_BIOG_MODEL(KFROM)%XFMONO=>XFMONO
!
! Current model is set to model KTO
XISOPOT=>GR_BIOG_MODEL(KTO)%XISOPOT
XMONOPOT=>GR_BIOG_MODEL(KTO)%XMONOPOT
XP_IACAN=>GR_BIOG_MODEL(KTO)%XP_IACAN
XIACAN=>GR_BIOG_MODEL(KTO)%XIACAN
XFISO=>GR_BIOG_MODEL(KTO)%XFISO
XFMONO=>GR_BIOG_MODEL(KTO)%XFMONO

END SUBROUTINE GR_BIOG_GOTO_MODEL

END MODULE MODD_GR_BIOG_n
