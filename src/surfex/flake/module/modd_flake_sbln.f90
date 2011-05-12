!     ################
      MODULE MODD_FLAKE_SBL_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################
!
!!****  *MODD_FLAKE_SBL_n - declaration of surface parameters for SBL
!!
!!    PURPOSE
!!    -------
!     Declaration of surface parameters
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
!!	V. Masson   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       07/2006
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE FLAKE_SBL_t
!
  INTEGER                       :: NLVL ! number      of levels in SBL
  REAL, POINTER, DIMENSION(:,:) :: XZ   ! height of middle of each level grid(m)
  REAL, POINTER, DIMENSION(:,:) :: XU   ! wind        at each level in SBL   (m/s)
  REAL, POINTER, DIMENSION(:,:) :: XT   ! temperature at each level in SBL   (m/s)
  REAL, POINTER, DIMENSION(:,:) :: XQ   ! humidity    at each level in SBL   (kg/m3)
  REAL, POINTER, DIMENSION(:,:) :: XTKE ! Tke         at each level in SBL   (m2/s2)
  REAL, POINTER, DIMENSION(:)   :: XLMO ! Monin-Obhukov length               (m)
  REAL, POINTER, DIMENSION(:,:) :: XP   ! pressure    at each level in SBL   (kg/m3)
!
  REAL, POINTER, DIMENSION(:,:) :: XDZ  ! depth       of each level in SBL   (m)
  REAL, POINTER, DIMENSION(:,:) :: XZF  ! height of bottom of each level grid(m)
  REAL, POINTER, DIMENSION(:,:) :: XDZF ! depth between  each level in SBL   (m)
!
END TYPE FLAKE_SBL_t

TYPE(FLAKE_SBL_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: FLAKE_SBL_MODEL

INTEGER, POINTER :: NLVL=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XZ=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XU=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XT=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XQ=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XTKE=>NULL()
REAL, POINTER, DIMENSION(:)   :: XLMO=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XP=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDZ=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XZF=>NULL()
REAL, POINTER, DIMENSION(:,:) :: XDZF=>NULL()

CONTAINS

SUBROUTINE FLAKE_SBL_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_FLAKE_SBL_N:FLAKE_SBL_GOTO_MODEL',0,ZHOOK_HANDLE)
FLAKE_SBL_MODEL(KFROM)%XZ=>XZ
FLAKE_SBL_MODEL(KFROM)%XU=>XU
FLAKE_SBL_MODEL(KFROM)%XT=>XT
FLAKE_SBL_MODEL(KFROM)%XQ=>XQ
FLAKE_SBL_MODEL(KFROM)%XTKE=>XTKE
FLAKE_SBL_MODEL(KFROM)%XLMO=>XLMO
FLAKE_SBL_MODEL(KFROM)%XP=>XP
FLAKE_SBL_MODEL(KFROM)%XDZ=>XDZ
FLAKE_SBL_MODEL(KFROM)%XZF=>XZF
FLAKE_SBL_MODEL(KFROM)%XDZF=>XDZF
!
! Current model is set to model KTO
NLVL=>FLAKE_SBL_MODEL(KTO)%NLVL
XZ=>FLAKE_SBL_MODEL(KTO)%XZ
XU=>FLAKE_SBL_MODEL(KTO)%XU
XT=>FLAKE_SBL_MODEL(KTO)%XT
XQ=>FLAKE_SBL_MODEL(KTO)%XQ
XTKE=>FLAKE_SBL_MODEL(KTO)%XTKE
XLMO=>FLAKE_SBL_MODEL(KTO)%XLMO
XP=>FLAKE_SBL_MODEL(KTO)%XP
XDZ=>FLAKE_SBL_MODEL(KTO)%XDZ
XZF=>FLAKE_SBL_MODEL(KTO)%XZF
XDZF=>FLAKE_SBL_MODEL(KTO)%XDZF

IF (LHOOK) CALL DR_HOOK('MODD_FLAKE_SBL_N:FLAKE_SBL_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE FLAKE_SBL_GOTO_MODEL

END MODULE MODD_FLAKE_SBL_n
