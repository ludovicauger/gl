!     ##################
      MODULE MODD_SURF_ATM_GRID_n
      USE PARKIND1, ONLY : JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     ##################
!
!!****  *MODD_SURF_ATM_GRID - declaration of SURF_ATM grid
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

TYPE SURF_ATM_GRID_t
!-------------------------------------------------------------------------------
!
! Grid definition
!
  INTEGER                         :: NDIM        ! number of points
  CHARACTER(LEN=10)               :: CGRID       ! grid type
!                                              ! "NONE        " : no grid computations
!                                              ! "CONF PROJ   " : conformal projection
!
  REAL, POINTER,     DIMENSION(:) :: XGRID_PAR   ! lits of parameters used to define the grid
!                                              ! (depends on value of CGRID)
  INTEGER                         :: NGRID_PAR   ! size of XGRID_PAR
!
!-------------------------------------------------------------------------------
!
! General surface parameters:
!
  REAL, POINTER, DIMENSION(:) :: XLAT        ! latitude (degrees +North)               (-)
  REAL, POINTER, DIMENSION(:) :: XLON        ! longitude (degrees +East)               (-)
  REAL, POINTER, DIMENSION(:) :: XMESH_SIZE  ! mesh size                               (m2)
  REAL, POINTER, DIMENSION(:) :: XJPDIR      ! heading of J direction (deg from N clockwise)
!-------------------------------------------------------------------------------
!

END TYPE SURF_ATM_GRID_t

TYPE(SURF_ATM_GRID_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: SURF_ATM_GRID_MODEL

INTEGER, POINTER :: NDIM=>NULL()
CHARACTER(LEN=10), POINTER :: CGRID=>NULL()
REAL, POINTER,     DIMENSION(:) :: XGRID_PAR=>NULL()
INTEGER, POINTER :: NGRID_PAR=>NULL()
REAL, POINTER, DIMENSION(:) :: XLAT=>NULL()
REAL, POINTER, DIMENSION(:) :: XLON=>NULL()
REAL, POINTER, DIMENSION(:) :: XMESH_SIZE=>NULL()
REAL, POINTER, DIMENSION(:) :: XJPDIR=>NULL()

CONTAINS

SUBROUTINE SURF_ATM_GRID_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MODD_SURF_ATM_GRID_N:SURF_ATM_GRID_GOTO_MODEL',0,ZHOOK_HANDLE)
SURF_ATM_GRID_MODEL(KFROM)%XGRID_PAR=>XGRID_PAR
SURF_ATM_GRID_MODEL(KFROM)%XLAT=>XLAT
SURF_ATM_GRID_MODEL(KFROM)%XLON=>XLON
SURF_ATM_GRID_MODEL(KFROM)%XMESH_SIZE=>XMESH_SIZE
SURF_ATM_GRID_MODEL(KFROM)%XJPDIR=>XJPDIR
!
! Current model is set to model KTO
NDIM=>SURF_ATM_GRID_MODEL(KTO)%NDIM
CGRID=>SURF_ATM_GRID_MODEL(KTO)%CGRID
XGRID_PAR=>SURF_ATM_GRID_MODEL(KTO)%XGRID_PAR
NGRID_PAR=>SURF_ATM_GRID_MODEL(KTO)%NGRID_PAR
XLAT=>SURF_ATM_GRID_MODEL(KTO)%XLAT
XLON=>SURF_ATM_GRID_MODEL(KTO)%XLON
XMESH_SIZE=>SURF_ATM_GRID_MODEL(KTO)%XMESH_SIZE
XJPDIR=>SURF_ATM_GRID_MODEL(KTO)%XJPDIR

IF (LHOOK) CALL DR_HOOK('MODD_SURF_ATM_GRID_N:SURF_ATM_GRID_GOTO_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE SURF_ATM_GRID_GOTO_MODEL

END MODULE MODD_SURF_ATM_GRID_n
