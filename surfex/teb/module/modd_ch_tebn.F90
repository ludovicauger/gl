!     #####################
      MODULE MODD_CH_TEB_n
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

TYPE CH_TEB_t
!
  CHARACTER(LEN=6)              :: CCH_DRY_DEP              !  deposition scheme
  REAL, DIMENSION(:,:), POINTER :: XDEP=>NULL()                     ! final dry deposition
                                                            ! velocity  for town
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSV=>NULL()            ! name of the scalar var.
  INTEGER    :: NSV_CHSBEG, NSV_CHSEND                      ! chemical begin and ending
                                                            ! index of the HSV/CSV array
  INTEGER    :: NSV_DSTBEG, NSV_DSTEND                      ! dust begin and ending
  INTEGER    :: NSV_SLTBEG, NSV_SLTEND                      ! sea salt begin and ending
  INTEGER    :: NSV_AERBEG, NSV_AEREND                      ! aerosol begin and ending

  INTEGER    :: NBEQ                                        ! number of chemical species
                                                            ! in the surface scheme
 INTEGER    :: NDSTEQ                                      ! number of dust species
 INTEGER    :: NSLTEQ                                      ! number of sea salt species
 INTEGER    :: NAEREQ                                      ! number of aerosol species
                                                            ! in the surface sch
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CCH_NAMES=>NULL()      ! NAME OF CHEMICAL SPECIES
                                                            ! (FOR DIAG ONLY)
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CDSTNAMES=>NULL()
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSLTNAMES=>NULL()
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CAER_NAMES =>NULL()

!
END TYPE CH_TEB_t

TYPE(CH_TEB_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: CH_TEB_MODEL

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

SUBROUTINE CH_TEB_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_CH_TEB_N:CH_TEB_GOTO_MODEL',0,ZHOOK_HANDLE)
CH_TEB_MODEL(KFROM)%XDEP=>XDEP
CH_TEB_MODEL(KFROM)%CSV=>CSV
CH_TEB_MODEL(KFROM)%CCH_NAMES=>CCH_NAMES
CH_TEB_MODEL(KFROM)%CDSTNAMES=>CDSTNAMES
CH_TEB_MODEL(KFROM)%CSLTNAMES=>CSLTNAMES
CH_TEB_MODEL(KFROM)%CAER_NAMES=>CAER_NAMES

!
! Current model is set to model KTO
CCH_DRY_DEP=>CH_TEB_MODEL(KTO)%CCH_DRY_DEP
XDEP=>CH_TEB_MODEL(KTO)%XDEP
CSV=>CH_TEB_MODEL(KTO)%CSV
NSV_CHSBEG=>CH_TEB_MODEL(KTO)%NSV_CHSBEG
NSV_CHSEND=>CH_TEB_MODEL(KTO)%NSV_CHSEND
NBEQ=>CH_TEB_MODEL(KTO)%NBEQ
CCH_NAMES=>CH_TEB_MODEL(KTO)%CCH_NAMES
NSV_DSTBEG=>CH_TEB_MODEL(KTO)%NSV_DSTBEG
NSV_DSTEND=>CH_TEB_MODEL(KTO)%NSV_DSTEND
NDSTEQ=>CH_TEB_MODEL(KTO)%NDSTEQ
CDSTNAMES=>CH_TEB_MODEL(KTO)%CDSTNAMES
NSV_SLTBEG=>CH_TEB_MODEL(KTO)%NSV_SLTBEG
NSV_SLTEND=>CH_TEB_MODEL(KTO)%NSV_SLTEND
NSLTEQ=>CH_TEB_MODEL(KTO)%NSLTEQ
CSLTNAMES=>CH_TEB_MODEL(KTO)%CSLTNAMES
NSV_AERBEG=>CH_TEB_MODEL(KTO)%NSV_AERBEG
NSV_AEREND=>CH_TEB_MODEL(KTO)%NSV_AEREND
NAEREQ=>CH_TEB_MODEL(KTO)%NAEREQ
CAER_NAMES=>CH_TEB_MODEL(KTO)%CAER_NAMES

IF (LHOOK) CALL DR_HOOK('MODD_CH_TEB_N:CH_TEB_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE CH_TEB_GOTO_MODEL

END MODULE MODD_CH_TEB_n
