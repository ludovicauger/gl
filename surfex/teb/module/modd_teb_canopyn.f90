!     ################
      MODULE MODD_TEB_CANOPY_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ################
!
!!****  *MODD_TEB_CANOPY_n - declaration of surface parameters for urban canopy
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

TYPE TEB_CANOPY_t
!
  INTEGER                       :: NLVL ! number      of levels in canopy
  REAL, POINTER, DIMENSION(:,:) :: XZ   ! height of middle of each level grid   (m)
  REAL, POINTER, DIMENSION(:,:) :: XU   ! wind        at each level in canopy   (m/s)
  REAL, POINTER, DIMENSION(:,:) :: XT   ! temperature at each level in canopy   (m/s)
  REAL, POINTER, DIMENSION(:,:) :: XQ   ! humidity    at each level in canopy   (kg/m3)
  REAL, POINTER, DIMENSION(:,:) :: XTKE ! Tke         at each level in canopy   (m2/s2)
  REAL, POINTER, DIMENSION(:)   :: XLMO ! Monin-Obhukov length                  (m)
  REAL, POINTER, DIMENSION(:,:) :: XP   ! pressure    at each level in canopy   (kg/m3)
!
  REAL, POINTER, DIMENSION(:,:) :: XDZ  ! depth       of each level in canopy   (m)
  REAL, POINTER, DIMENSION(:,:) :: XZF  ! height of bottom of each level grid   (m)
  REAL, POINTER, DIMENSION(:,:) :: XDZF ! depth between  each level in canopy   (m)
!
END TYPE TEB_CANOPY_t

TYPE(TEB_CANOPY_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: TEB_CANOPY_MODEL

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

SUBROUTINE TEB_CANOPY_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_TEB_CANOPY_N:TEB_CANOPY_GOTO_MODEL',0,ZHOOK_HANDLE)
TEB_CANOPY_MODEL(KFROM)%XZ=>XZ
TEB_CANOPY_MODEL(KFROM)%XU=>XU
TEB_CANOPY_MODEL(KFROM)%XT=>XT
TEB_CANOPY_MODEL(KFROM)%XQ=>XQ
TEB_CANOPY_MODEL(KFROM)%XTKE=>XTKE
TEB_CANOPY_MODEL(KFROM)%XLMO=>XLMO
TEB_CANOPY_MODEL(KFROM)%XP=>XP
TEB_CANOPY_MODEL(KFROM)%XDZ=>XDZ
TEB_CANOPY_MODEL(KFROM)%XZF=>XZF
TEB_CANOPY_MODEL(KFROM)%XDZF=>XDZF
!
! Current model is set to model KTO
NLVL=>TEB_CANOPY_MODEL(KTO)%NLVL
XZ=>TEB_CANOPY_MODEL(KTO)%XZ
XU=>TEB_CANOPY_MODEL(KTO)%XU
XT=>TEB_CANOPY_MODEL(KTO)%XT
XQ=>TEB_CANOPY_MODEL(KTO)%XQ
XTKE=>TEB_CANOPY_MODEL(KTO)%XTKE
XLMO=>TEB_CANOPY_MODEL(KTO)%XLMO
XP=>TEB_CANOPY_MODEL(KTO)%XP
XDZ=>TEB_CANOPY_MODEL(KTO)%XDZ
XZF=>TEB_CANOPY_MODEL(KTO)%XZF
XDZF=>TEB_CANOPY_MODEL(KTO)%XDZF

IF (LHOOK) CALL DR_HOOK('MODD_TEB_CANOPY_N:TEB_CANOPY_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE TEB_CANOPY_GOTO_MODEL

END MODULE MODD_TEB_CANOPY_n
