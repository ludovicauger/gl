!     ##################
      MODULE MODD_SEAFLUX_GRID_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##################
!
!!****  *MODD_SEAFLUX_GRID - declaration of SEAFLUX grid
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
!!	V. Masson  *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       01/2004
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_SURFMAX, ONLY: JPMODELMAX
IMPLICIT NONE

TYPE SEAFLUX_GRID_t
!-------------------------------------------------------------------------------
!
! Grid definition
!
  INTEGER                         :: NDIM        ! number of points
  CHARACTER(LEN=10)               :: CGRID       ! grid type
!                                              ! "NONE        " : no grid computations
!                                              ! "CONF PROJ   " : conformal projection
!                                              ! "SURF ATM    " : SEA points of surf. atm. grid
!
  REAL, POINTER,     DIMENSION(:) :: XGRID_PAR   ! lits of parameters used to define the grid
!                                              ! (depends on value of CGRID)
!
!-------------------------------------------------------------------------------
!
! General surface parameters:
!
  REAL, POINTER, DIMENSION(:) :: XLAT        ! latitude (degrees +North)               (-)
  REAL, POINTER, DIMENSION(:) :: XLON        ! longitude (degrees +East)               (-)
  REAL, POINTER, DIMENSION(:) :: XMESH_SIZE  ! mesh size                               (m2)
!-------------------------------------------------------------------------------
!

END TYPE SEAFLUX_GRID_t

TYPE(SEAFLUX_GRID_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: SEAFLUX_GRID_MODEL

INTEGER, POINTER :: NDIM=>NULL()
CHARACTER(LEN=10), POINTER :: CGRID=>NULL()
REAL, POINTER,     DIMENSION(:) :: XGRID_PAR=>NULL()
REAL, POINTER, DIMENSION(:) :: XLAT=>NULL()
REAL, POINTER, DIMENSION(:) :: XLON=>NULL()
REAL, POINTER, DIMENSION(:) :: XMESH_SIZE=>NULL()

CONTAINS

SUBROUTINE SEAFLUX_GRID_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_SEAFLUX_GRID_N:SEAFLUX_GRID_GOTO_MODEL',0,ZHOOK_HANDLE)
SEAFLUX_GRID_MODEL(KFROM)%XGRID_PAR=>XGRID_PAR
SEAFLUX_GRID_MODEL(KFROM)%XLAT=>XLAT
SEAFLUX_GRID_MODEL(KFROM)%XLON=>XLON
SEAFLUX_GRID_MODEL(KFROM)%XMESH_SIZE=>XMESH_SIZE
!
! Current model is set to model KTO
NDIM=>SEAFLUX_GRID_MODEL(KTO)%NDIM
CGRID=>SEAFLUX_GRID_MODEL(KTO)%CGRID
XGRID_PAR=>SEAFLUX_GRID_MODEL(KTO)%XGRID_PAR
XLAT=>SEAFLUX_GRID_MODEL(KTO)%XLAT
XLON=>SEAFLUX_GRID_MODEL(KTO)%XLON
XMESH_SIZE=>SEAFLUX_GRID_MODEL(KTO)%XMESH_SIZE

IF (LHOOK) CALL DR_HOOK('MODD_SEAFLUX_GRID_N:SEAFLUX_GRID_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE SEAFLUX_GRID_GOTO_MODEL

END MODULE MODD_SEAFLUX_GRID_n
