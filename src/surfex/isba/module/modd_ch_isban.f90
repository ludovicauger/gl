!     #####################
      MODULE MODD_CH_ISBA_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ######################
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
!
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

TYPE CH_ISBA_t
!
  CHARACTER(LEN=28)  :: CCHEM_SURF_FILE  ! name of general (chemical) purpose ASCII input file
  CHARACTER(LEN=6)                :: CCH_DRY_DEP            !  deposition scheme
  REAL, DIMENSION(:,:,:), POINTER :: XDEP =>NULL()                  ! final dry deposition
                                                            ! velocity  for nature
  REAL, DIMENSION(:,:),   POINTER :: XSOILRC_SO2 =>NULL()           ! for SO2
  REAL, DIMENSION(:,:),   POINTER :: XSOILRC_O3 =>NULL()            ! for O3
  LOGICAL                         :: LCH_BIO_FLUX           ! flag for the calculation of
                                                            ! biogenic fluxes
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSV =>NULL()           ! name of the scalar var.
  INTEGER    :: NSV_CHSBEG, NSV_CHSEND                      ! chemical begin and ending
                                                            ! index of the HSV/CSV array
  INTEGER    :: NBEQ                                        ! number of chemical species
                                                            ! in the surface scheme
  INTEGER    :: NSV_DSTBEG, NSV_DSTEND                      ! index of first and last dust
!                                                           ! related scalar variable
  INTEGER    :: NSV_SLTBEG, NSV_SLTEND                      ! index of first and last sea salt
!                                                           ! related scalar variable
  INTEGER    :: NSV_AERBEG, NSV_AEREND                      ! index of first and last dust
!                                                           ! related scalar variable
  INTEGER    :: NDSTEQ                                      ! number of dust related species
!                                                           ! in scalar variables list
  INTEGER    :: NAEREQ                                      ! number of aerosol species
  INTEGER    :: NSLTEQ                                      ! number of sea salt related species
!                                                           ! in scalar variables list
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CCH_NAMES =>NULL()     ! NAME OF CHEMICAL SPECIES
                                                            ! (FOR DIAG ONLY)
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CAER_NAMES =>NULL()     ! NAME OF CHEMICAL SPECIES
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CDSTNAMES =>NULL()     ! NAME OF CHEMICAL SPECIES
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSLTNAMES =>NULL()     ! NAME OF CHEMICAL SPECIES

!
END TYPE CH_ISBA_t

TYPE(CH_ISBA_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: CH_ISBA_MODEL

CHARACTER(LEN=28), POINTER :: CCHEM_SURF_FILE=>NULL()
CHARACTER(LEN=6), POINTER :: CCH_DRY_DEP=>NULL()
REAL, DIMENSION(:,:,:), POINTER :: XDEP=>NULL()
REAL, DIMENSION(:,:),   POINTER :: XSOILRC_SO2=>NULL()
REAL, DIMENSION(:,:),   POINTER :: XSOILRC_O3=>NULL()
LOGICAL, POINTER :: LCH_BIO_FLUX=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSV=>NULL()
INTEGER, POINTER :: NSV_CHSBEG=>NULL(), NSV_CHSEND=>NULL()
INTEGER, POINTER :: NSV_AERBEG=>NULL(), NSV_AEREND=>NULL()
INTEGER, POINTER :: NSV_DSTBEG=>NULL(), NSV_DSTEND=>NULL()
INTEGER, POINTER :: NSV_SLTBEG=>NULL(), NSV_SLTEND=>NULL()
INTEGER, POINTER :: NBEQ=>NULL()
INTEGER, POINTER :: NAEREQ=>NULL()
INTEGER, POINTER :: NDSTEQ=>NULL()
INTEGER, POINTER :: NSLTEQ=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CCH_NAMES=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CAER_NAMES=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CDSTNAMES=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSLTNAMES=>NULL()

CONTAINS

SUBROUTINE CH_ISBA_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_CH_ISBA_N:CH_ISBA_GOTO_MODEL',0,ZHOOK_HANDLE)
CH_ISBA_MODEL(KFROM)%XDEP=>XDEP
CH_ISBA_MODEL(KFROM)%XSOILRC_SO2=>XSOILRC_SO2
CH_ISBA_MODEL(KFROM)%XSOILRC_O3=>XSOILRC_O3
CH_ISBA_MODEL(KFROM)%CSV=>CSV
CH_ISBA_MODEL(KFROM)%CCH_NAMES=>CCH_NAMES
CH_ISBA_MODEL(KFROM)%CDSTNAMES=>CDSTNAMES
CH_ISBA_MODEL(KFROM)%CSLTNAMES=>CSLTNAMES
CH_ISBA_MODEL(KFROM)%CAER_NAMES=>CAER_NAMES

!
! Current model is set to model KTO
CCHEM_SURF_FILE=>CH_ISBA_MODEL(KTO)%CCHEM_SURF_FILE
CCH_DRY_DEP=>CH_ISBA_MODEL(KTO)%CCH_DRY_DEP
XDEP=>CH_ISBA_MODEL(KTO)%XDEP
XSOILRC_SO2=>CH_ISBA_MODEL(KTO)%XSOILRC_SO2
XSOILRC_O3=>CH_ISBA_MODEL(KTO)%XSOILRC_O3
LCH_BIO_FLUX=>CH_ISBA_MODEL(KTO)%LCH_BIO_FLUX
CSV=>CH_ISBA_MODEL(KTO)%CSV
NSV_CHSBEG=>CH_ISBA_MODEL(KTO)%NSV_CHSBEG
NSV_CHSEND=>CH_ISBA_MODEL(KTO)%NSV_CHSEND
NBEQ=>CH_ISBA_MODEL(KTO)%NBEQ
NSV_DSTBEG=>CH_ISBA_MODEL(KTO)%NSV_DSTBEG
NSV_DSTEND=>CH_ISBA_MODEL(KTO)%NSV_DSTEND
NDSTEQ=>CH_ISBA_MODEL(KTO)%NDSTEQ
NSV_SLTBEG=>CH_ISBA_MODEL(KTO)%NSV_SLTBEG
NSV_SLTEND=>CH_ISBA_MODEL(KTO)%NSV_SLTEND
NSLTEQ=>CH_ISBA_MODEL(KTO)%NSLTEQ
NSV_AERBEG=>CH_ISBA_MODEL(KTO)%NSV_AERBEG
NSV_AEREND=>CH_ISBA_MODEL(KTO)%NSV_AEREND
NAEREQ=>CH_ISBA_MODEL(KTO)%NAEREQ
CCH_NAMES=>CH_ISBA_MODEL(KTO)%CCH_NAMES
CAER_NAMES=>CH_ISBA_MODEL(KTO)%CAER_NAMES
CDSTNAMES=>CH_ISBA_MODEL(KTO)%CDSTNAMES
CSLTNAMES=>CH_ISBA_MODEL(KTO)%CSLTNAMES

IF (LHOOK) CALL DR_HOOK('MODD_CH_ISBA_N:CH_ISBA_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE CH_ISBA_GOTO_MODEL

END MODULE MODD_CH_ISBA_n
