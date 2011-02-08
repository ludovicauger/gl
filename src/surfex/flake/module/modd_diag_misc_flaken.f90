!     ############################
      MODULE MODD_DIAG_MISC_FLAKE_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ############################
!
!!****  *MODD_DIAG_MISC_FLAKE - declaration of diagnostic variables for FLAKE scheme
!!
!!    PURPOSE
!!    -------
!
!!
!!**  IMPLICIT ARGUMENTS
!!    ------------------
!!      None 
!!
!!    REFERENCE
!!    ---------
!!
!!    AUTHOR
!!    ------
!!	P. Le Moigne   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       07/10/04
!
!
!*       0.   DECLARATIONS
!             ------------
!
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE DIAG_MISC_FLAKE_t
!------------------------------------------------------------------------------
!
  LOGICAL :: LWATER_PROFILE   ! flag for miscellaneous terms of FLake scheme
!
!* miscellaneous variables
!
  REAL, POINTER, DIMENSION(:) :: XZWAT_PROFILE ! depth of output levels (m) in namelist
  REAL, POINTER, DIMENSION(:)   :: XZW_PROFILE ! depth of output levels (m)
  REAL, POINTER, DIMENSION(:,:) :: XTW_PROFILE ! Water temperature in output levels (K)
!
!
!------------------------------------------------------------------------------
!

END TYPE DIAG_MISC_FLAKE_t

TYPE(DIAG_MISC_FLAKE_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: DIAG_MISC_FLAKE_MODEL

LOGICAL, POINTER :: LWATER_PROFILE=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZWAT_PROFILE=>NULL()
REAL, POINTER, DIMENSION(:)   :: XZW_PROFILE=>NULL()
REAL, POINTER, DIMENSION(:,:)   :: XTW_PROFILE=>NULL()

CONTAINS

SUBROUTINE DIAG_MISC_FLAKE_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_DIAG_MISC_FLAKE_N:DIAG_MISC_FLAKE_GOTO_MODEL',0,ZHOOK_HANDLE)
DIAG_MISC_FLAKE_MODEL(KFROM)%XZWAT_PROFILE=>XZWAT_PROFILE
DIAG_MISC_FLAKE_MODEL(KFROM)%XZW_PROFILE=>XZW_PROFILE
DIAG_MISC_FLAKE_MODEL(KFROM)%XTW_PROFILE=>XTW_PROFILE
!
! Current model is set to model KTO
LWATER_PROFILE=>DIAG_MISC_FLAKE_MODEL(KTO)%LWATER_PROFILE
XZWAT_PROFILE=>DIAG_MISC_FLAKE_MODEL(KTO)%XZWAT_PROFILE
XZWAT_PROFILE=>DIAG_MISC_FLAKE_MODEL(KTO)%XZWAT_PROFILE
XTW_PROFILE=>DIAG_MISC_FLAKE_MODEL(KTO)%XTW_PROFILE

IF (LHOOK) CALL DR_HOOK('MODD_DIAG_MISC_FLAKE_N:DIAG_MISC_FLAKE_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE DIAG_MISC_FLAKE_GOTO_MODEL

END MODULE MODD_DIAG_MISC_FLAKE_n
