!     #####################
      MODULE MODD_CH_SURF_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #####################
!
!!
!!    PURPOSE
!!    -------
!     
!   
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None
!!
!!
!!    AUTHOR
!!    ------
!!  P. Tulet   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!  16/07/03 (P. Tulet)  restructured for externalization
!------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE CH_SURF_t
!
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CCH_NAMES ! NAME OF CHEMICAL
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CAER_NAMES ! NAME OF AEROSOL SPECIES
                                                       ! SPECIES (FOR DIAG ONLY)
  CHARACTER(LEN=28)             :: CCHEM_SURF_FILE     ! name of general 
                                                       ! (chemical) purpose
                                                       ! ASCII input file
  REAL, DIMENSION(:), POINTER   :: XCONVERSION         ! emission unit 
                                                       ! conversion factor
  LOGICAL  :: LCH_SURF_EMIS                            ! T : chemical emissions
                                                       ! are used
  LOGICAL  :: LCH_EMIS                                 ! T : chemical emissions
                                                       ! are present in the file
  LOGICAL  :: LRW_CH_EMIS                              ! flag to call read and
                                                       ! write emissions routine
!
END TYPE CH_SURF_t

TYPE(CH_SURF_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: CH_SURF_MODEL

CHARACTER(LEN=6), DIMENSION(:), POINTER :: CCH_NAMES=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CAER_NAMES=>NULL()
CHARACTER(LEN=28), POINTER :: CCHEM_SURF_FILE=>NULL()
REAL, DIMENSION(:), POINTER   :: XCONVERSION=>NULL()
LOGICAL, POINTER :: LCH_SURF_EMIS=>NULL()
LOGICAL, POINTER :: LCH_EMIS=>NULL()
LOGICAL, POINTER :: LRW_CH_EMIS=>NULL()

CONTAINS

SUBROUTINE CH_SURF_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_CH_SURF_N:CH_SURF_GOTO_MODEL',0,ZHOOK_HANDLE)
CH_SURF_MODEL(KFROM)%CCH_NAMES=>CCH_NAMES
CH_SURF_MODEL(KFROM)%CAER_NAMES=>CAER_NAMES
CH_SURF_MODEL(KFROM)%XCONVERSION=>XCONVERSION
!
! Current model is set to model KTO
CCH_NAMES=>CH_SURF_MODEL(KTO)%CCH_NAMES
CAER_NAMES=>CH_SURF_MODEL(KTO)%CAER_NAMES
CCHEM_SURF_FILE=>CH_SURF_MODEL(KTO)%CCHEM_SURF_FILE
XCONVERSION=>CH_SURF_MODEL(KTO)%XCONVERSION
LCH_SURF_EMIS=>CH_SURF_MODEL(KTO)%LCH_SURF_EMIS
LCH_EMIS=>CH_SURF_MODEL(KTO)%LCH_EMIS
LRW_CH_EMIS=>CH_SURF_MODEL(KTO)%LRW_CH_EMIS

IF (LHOOK) CALL DR_HOOK('MODD_CH_SURF_N:CH_SURF_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE CH_SURF_GOTO_MODEL

END MODULE MODD_CH_SURF_n
