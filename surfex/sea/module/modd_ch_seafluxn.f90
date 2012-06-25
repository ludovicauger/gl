!     #####################
      MODULE MODD_CH_SEAFLUX_n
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

TYPE CH_SEAFLUX_t
!
  CHARACTER(LEN=6)              :: CCH_DRY_DEP              !  deposition scheme
  REAL, DIMENSION(:,:), POINTER :: XDEP =>NULL()                    ! final dry deposition
                                                            ! velocity  for sea
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSV =>NULL()           ! name of the scalar var.
  INTEGER    :: NSV_CHSBEG, NSV_CHSEND                      ! chemical begin and ending
                                                            ! index of the HSV/CSV array
  INTEGER    :: NSV_DSTBEG, NSV_DSTEND                      ! dust begin and ending
  INTEGER    :: NSV_SLTBEG, NSV_SLTEND                      ! sea salt begin and ending
  INTEGER    :: NSV_AERBEG, NSV_AEREND                      ! aerosol begin and ending
  INTEGER    :: NBEQ                                        ! number of chemical species
  INTEGER    :: NDSTEQ                                      ! number of dust species
  INTEGER    :: NSLTEQ                                      ! number of sea salt species
  INTEGER    :: NAEREQ                                      ! number of aerosol species
                                                            ! in the surface scheme
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CCH_NAMES=>NULL()      ! NAME OF CHEMICAL SPECIES
                                                            ! (FOR DIAG ONLY)
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CDSTNAMES=>NULL()
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSLTNAMES=>NULL()
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CAER_NAMES=>NULL()
!
END TYPE CH_SEAFLUX_t

TYPE(CH_SEAFLUX_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: CH_SEAFLUX_MODEL

CHARACTER(LEN=6), POINTER :: CCH_DRY_DEP=>NULL()
REAL, DIMENSION(:,:), POINTER :: XDEP=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSV=>NULL()
INTEGER, POINTER :: NSV_CHSBEG=>NULL(), NSV_CHSEND=>NULL()
INTEGER, POINTER :: NSV_DSTBEG=>NULL(), NSV_DSTEND=>NULL()
INTEGER, POINTER :: NSV_SLTBEG=>NULL(), NSV_SLTEND=>NULL()
INTEGER, POINTER :: NSV_AERBEG=>NULL(), NSV_AEREND=>NULL()
INTEGER, POINTER :: NBEQ=>NULL()
INTEGER, POINTER :: NDSTEQ=>NULL()
INTEGER, POINTER :: NSLTEQ=>NULL()
INTEGER, POINTER :: NAEREQ=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CCH_NAMES=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CDSTNAMES=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSLTNAMES=>NULL()
CHARACTER(LEN=6), DIMENSION(:), POINTER :: CAER_NAMES=>NULL()

CONTAINS

SUBROUTINE CH_SEAFLUX_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
CH_SEAFLUX_MODEL(KFROM)%XDEP=>XDEP
CH_SEAFLUX_MODEL(KFROM)%CSV=>CSV
CH_SEAFLUX_MODEL(KFROM)%CCH_NAMES=>CCH_NAMES
CH_SEAFLUX_MODEL(KFROM)%CDSTNAMES=>CDSTNAMES
CH_SEAFLUX_MODEL(KFROM)%CSLTNAMES=>CSLTNAMES
CH_SEAFLUX_MODEL(KFROM)%CAER_NAMES=>CAER_NAMES
!
! Current model is set to model KTO
CCH_DRY_DEP=>CH_SEAFLUX_MODEL(KTO)%CCH_DRY_DEP
XDEP=>CH_SEAFLUX_MODEL(KTO)%XDEP
CSV=>CH_SEAFLUX_MODEL(KTO)%CSV
NSV_CHSBEG=>CH_SEAFLUX_MODEL(KTO)%NSV_CHSBEG
NSV_CHSEND=>CH_SEAFLUX_MODEL(KTO)%NSV_CHSEND
NSV_DSTBEG=>CH_SEAFLUX_MODEL(KTO)%NSV_DSTBEG
NSV_DSTEND=>CH_SEAFLUX_MODEL(KTO)%NSV_DSTEND
NSV_SLTBEG=>CH_SEAFLUX_MODEL(KTO)%NSV_SLTBEG
NSV_SLTEND=>CH_SEAFLUX_MODEL(KTO)%NSV_SLTEND
NSV_AERBEG=>CH_SEAFLUX_MODEL(KTO)%NSV_AERBEG
NSV_AEREND=>CH_SEAFLUX_MODEL(KTO)%NSV_AEREND
NBEQ=>CH_SEAFLUX_MODEL(KTO)%NBEQ
NDSTEQ=>CH_SEAFLUX_MODEL(KTO)%NDSTEQ
NSLTEQ=>CH_SEAFLUX_MODEL(KTO)%NSLTEQ
NAEREQ=>CH_SEAFLUX_MODEL(KTO)%NAEREQ
CCH_NAMES=>CH_SEAFLUX_MODEL(KTO)%CCH_NAMES
CDSTNAMES=>CH_SEAFLUX_MODEL(KTO)%CDSTNAMES
CSLTNAMES=>CH_SEAFLUX_MODEL(KTO)%CSLTNAMES
CAER_NAMES=>CH_SEAFLUX_MODEL(KTO)%CAER_NAMES

END SUBROUTINE CH_SEAFLUX_GOTO_MODEL

END MODULE MODD_CH_SEAFLUX_n
