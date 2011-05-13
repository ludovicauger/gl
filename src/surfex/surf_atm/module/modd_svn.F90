!        ###############
         MODULE MODD_SV_n
         USE PARKIND1, ONLY : JPRB
         USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!        ###############
!
!!****  *MODD_NSV* - declaration of scalar variables numbers
!!
!!    PURPOSE
!!    -------
!!       Arrays to store the per-model NSV_* values number (suffix _A denote an array)
!!
!!    AUTHOR
!!    ------
!!      P. Tulet   Meteo-France
!!
!!    MODIFICATIONS
!!    -------------
!!      Original  01/2004
!!
!-------------------------------------------------------------------------------
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE SV_t
!
!###############################################################################
!
! variables updated for the current model
!
  CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSV ! name of the scalar variables
  INTEGER    :: NSV_CHSBEG, NSV_CHSEND    !  index of first and last gas chemistry related scalar variable
  INTEGER    :: NBEQ                      ! number of chemical gas species in the surface scheme
  INTEGER    :: NSV_DSTBEG, NSV_DSTEND    ! index of first and last dust related scalar variable
  INTEGER    :: NDSTEQ                    ! number of dust related species in scalar variables list
  INTEGER    :: NSV_SLTBEG, NSV_SLTEND    ! index of first and last sea salt related scalar variable
  INTEGER    :: NSLTEQ                    ! number of sea salt related species in scalar variables list
  INTEGER    :: NSV_AERBEG, NSV_AEREND    ! index of first and last aerosol related scalar variabl
  INTEGER    :: NAEREQ                    ! number of aerosols variables

!
!
END TYPE SV_t

TYPE(SV_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: SV_MODEL

CHARACTER(LEN=6), DIMENSION(:), POINTER :: CSV=>NULL()
INTEGER, POINTER :: NSV_CHSBEG=>NULL(), NSV_CHSEND=>NULL()
INTEGER, POINTER :: NBEQ=>NULL()
INTEGER, POINTER :: NSV_DSTBEG=>NULL(), NSV_DSTEND=>NULL()
INTEGER, POINTER :: NDSTEQ=>NULL()
INTEGER, POINTER :: NSV_SLTBEG=>NULL(), NSV_SLTEND=>NULL()
INTEGER, POINTER :: NSLTEQ=>NULL()
INTEGER, POINTER :: NSV_AERBEG=>NULL(), NSV_AEREND=>NULL()
INTEGER, POINTER :: NAEREQ=>NULL()

CONTAINS

SUBROUTINE SV_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_SV_N:SV_GOTO_MODEL',0,ZHOOK_HANDLE)
SV_MODEL(KFROM)%CSV=>CSV
!
! Current model is set to model KTO
CSV=>SV_MODEL(KTO)%CSV
NSV_CHSBEG=>SV_MODEL(KTO)%NSV_CHSBEG
NSV_CHSEND=>SV_MODEL(KTO)%NSV_CHSEND
NBEQ=>SV_MODEL(KTO)%NBEQ
NSV_DSTBEG=>SV_MODEL(KTO)%NSV_DSTBEG
NSV_DSTEND=>SV_MODEL(KTO)%NSV_DSTEND
NDSTEQ=>SV_MODEL(KTO)%NDSTEQ
NSV_SLTBEG=>SV_MODEL(KTO)%NSV_SLTBEG
NSV_SLTEND=>SV_MODEL(KTO)%NSV_SLTEND
NSLTEQ=>SV_MODEL(KTO)%NSLTEQ
NSV_AERBEG=>SV_MODEL(KTO)%NSV_AERBEG
NSV_AEREND=>SV_MODEL(KTO)%NSV_AEREND
NAEREQ=>SV_MODEL(KTO)%NAEREQ

IF (LHOOK) CALL DR_HOOK('MODD_SV_N:SV_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE SV_GOTO_MODEL

END MODULE MODD_SV_n
