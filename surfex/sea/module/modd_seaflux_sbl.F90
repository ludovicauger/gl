!     ################
      MODULE MODD_SEAFLUX_SBL_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################
!
!!****  *MODD_SEAFLUX_SBL_n - declaration of surface parameters for SBL scheme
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

TYPE SEAFLUX_SBL_t
!
  INTEGER                       :: NLVL ! number      of levels in SBL
  REAL, POINTER, DIMENSION(:,:) :: XZ   ! height of middle of each level grid   (m)
  REAL, POINTER, DIMENSION(:,:) :: XU   ! wind        at each level in SBL      (m/s)
  REAL, POINTER, DIMENSION(:,:) :: XT   ! temperature at each level in SBL      (m/s)
  REAL, POINTER, DIMENSION(:,:) :: XQ   ! humidity    at each level in SBL      (kg/m3)
  REAL, POINTER, DIMENSION(:,:) :: XTKE ! Tke         at each level in SBL      (m2/s2)
  REAL, POINTER, DIMENSION(:)   :: XLMO ! Monin-Obhukov length                  (m)
  REAL, POINTER, DIMENSION(:,:) :: XP   ! pressure    at each level in SBL      (kg/m3)
!
  REAL, POINTER, DIMENSION(:,:) :: XDZ  ! depth       of each level in SBL      (m)
  REAL, POINTER, DIMENSION(:,:) :: XZF  ! height of bottom of each level grid   (m)
  REAL, POINTER, DIMENSION(:,:) :: XDZF ! depth between  each level in SBL      (m)
!
END TYPE SEAFLUX_SBL_t

TYPE(SEAFLUX_SBL_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: SEAFLUX_SBL_MODEL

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

SUBROUTINE SEAFLUX_SBL_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_SEAFLUX_SBL_N:SEAFLUX_SBL_GOTO_MODEL',0,ZHOOK_HANDLE)
SEAFLUX_SBL_MODEL(KFROM)%XZ=>XZ
SEAFLUX_SBL_MODEL(KFROM)%XU=>XU
SEAFLUX_SBL_MODEL(KFROM)%XT=>XT
SEAFLUX_SBL_MODEL(KFROM)%XQ=>XQ
SEAFLUX_SBL_MODEL(KFROM)%XTKE=>XTKE
SEAFLUX_SBL_MODEL(KFROM)%XLMO=>XLMO
SEAFLUX_SBL_MODEL(KFROM)%XP=>XP
SEAFLUX_SBL_MODEL(KFROM)%XDZ=>XDZ
SEAFLUX_SBL_MODEL(KFROM)%XZF=>XZF
SEAFLUX_SBL_MODEL(KFROM)%XDZF=>XDZF
!
! Current model is set to model KTO
NLVL=>SEAFLUX_SBL_MODEL(KTO)%NLVL
XZ=>SEAFLUX_SBL_MODEL(KTO)%XZ
XU=>SEAFLUX_SBL_MODEL(KTO)%XU
XT=>SEAFLUX_SBL_MODEL(KTO)%XT
XQ=>SEAFLUX_SBL_MODEL(KTO)%XQ
XTKE=>SEAFLUX_SBL_MODEL(KTO)%XTKE
XLMO=>SEAFLUX_SBL_MODEL(KTO)%XLMO
XP=>SEAFLUX_SBL_MODEL(KTO)%XP
XDZ=>SEAFLUX_SBL_MODEL(KTO)%XDZ
XZF=>SEAFLUX_SBL_MODEL(KTO)%XZF
XDZF=>SEAFLUX_SBL_MODEL(KTO)%XDZF

IF (LHOOK) CALL DR_HOOK('MODD_SEAFLUX_SBL_N:SEAFLUX_SBL_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE SEAFLUX_SBL_GOTO_MODEL

END MODULE MODD_SEAFLUX_SBL_n
