!     ##################
      MODULE MODD_OCEAN_GRID_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##################
!
!!****  *MODD_OCEAN_GRID_n - declaration of grid for oceanic model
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
!!	C. Lebeaupin Brossier   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       01/2008
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE
!
INTEGER, PARAMETER                :: NOCKMIN=0  !first ocean level indice
INTEGER, PARAMETER                :: NOCKMAX=40 ! last ocean level indice
!
!------------------------------------------------------------------------------
!
TYPE OCEAN_GRID_t
!-------------------------------------------------------------------------------
!
! Grid definition
!
  REAL,POINTER,     DIMENSION(:)  :: XK1,XK2,XK3,XK4 !oceanic lengths between levels
  REAL,POINTER,     DIMENSION(:)  :: XZHOC           !oceanic levels depth
  REAL,POINTER,     DIMENSION(:)  :: XZ2,XDZ1,XDZ2   !oceanic levels and inter-levels
  REAL,POINTER,     DIMENSION(:)  :: XRAY            !solar penetration coef. 
!
!-------------------------------------------------------------------------------
!

END TYPE OCEAN_GRID_t

TYPE(OCEAN_GRID_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: OCEAN_GRID_MODEL


REAL, POINTER, DIMENSION(:) :: XK1=>NULL()
REAL, POINTER, DIMENSION(:) :: XK2=>NULL()
REAL, POINTER, DIMENSION(:) :: XK3=>NULL()
REAL, POINTER, DIMENSION(:) :: XK4=>NULL()
REAL, POINTER, DIMENSION(:) :: XZHOC=>NULL()
REAL, POINTER, DIMENSION(:) :: XZ2=>NULL()
REAL, POINTER, DIMENSION(:) :: XDZ1=>NULL()
REAL, POINTER, DIMENSION(:) :: XDZ2=>NULL()
REAL, POINTER, DIMENSION(:) :: XRAY=>NULL()

CONTAINS

SUBROUTINE OCEAN_GRID_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_OCEAN_GRID_N:OCEAN_GRID_GOTO_MODEL',0,ZHOOK_HANDLE)
OCEAN_GRID_MODEL(KFROM)%XK1=>XK1
OCEAN_GRID_MODEL(KFROM)%XK2=>XK2
OCEAN_GRID_MODEL(KFROM)%XK3=>XK3
OCEAN_GRID_MODEL(KFROM)%XK4=>XK4
OCEAN_GRID_MODEL(KFROM)%XZHOC=>XZHOC
OCEAN_GRID_MODEL(KFROM)%XZ2=>XZ2
OCEAN_GRID_MODEL(KFROM)%XDZ1=>XDZ1
OCEAN_GRID_MODEL(KFROM)%XDZ2=>XDZ2
OCEAN_GRID_MODEL(KFROM)%XRAY=>XRAY
!
! Current model is set to model KTO
XK1=>OCEAN_GRID_MODEL(KTO)%XK1
XK2=>OCEAN_GRID_MODEL(KTO)%XK2
XK3=>OCEAN_GRID_MODEL(KTO)%XK3
XK4=>OCEAN_GRID_MODEL(KTO)%XK4
XZHOC=>OCEAN_GRID_MODEL(KTO)%XZHOC
XZ2=>OCEAN_GRID_MODEL(KTO)%XZ2
XDZ1=>OCEAN_GRID_MODEL(KTO)%XDZ1
XDZ2=>OCEAN_GRID_MODEL(KTO)%XDZ2
XRAY=>OCEAN_GRID_MODEL(KTO)%XRAY
IF (LHOOK) CALL DR_HOOK('MODD_OCEAN_GRID_N:OCEAN_GRID_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE OCEAN_GRID_GOTO_MODEL

END MODULE MODD_OCEAN_GRID_n
