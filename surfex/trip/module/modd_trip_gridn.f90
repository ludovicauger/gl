!##################
MODULE MODD_TRIP_GRID_n
!##################
!
!!****  *MODD_TRIP_GRID_n - declaration of grid for TRIP scheme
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
!!	B. Decharme   *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       05/2008
!
!*       0.   DECLARATIONS
!             ------------
!
USE MODD_TRIPMAX, ONLY: JPMODELMAX
!
IMPLICIT NONE
!
TYPE TRIP_GRID_t
!-------------------------------------------------------------------------------
!
! Grid definition
!
  REAL, POINTER,  DIMENSION(:)      :: XGRID_TRIP ! lits of parameters used to define the grid
!
!-------------------------------------------------------------------------------
!
  REAL, POINTER, DIMENSION(:,:)    :: XAREA       ! 2d grid area [m²]
!
!
  LOGICAL, POINTER, DIMENSION(:,:) :: GMASK       !Logical Mask for 1D to 2D
!                                                  or 2D to 1D conversion
!
!-------------------------------------------------------------------------------
!
END TYPE TRIP_GRID_t
!
TYPE(TRIP_GRID_t), DIMENSION(JPMODELMAX), TARGET, SAVE :: TRIP_GRID_MODEL
!
REAL, POINTER,    DIMENSION(:)   :: XGRID_TRIP=>NULL()
REAL, POINTER,    DIMENSION(:,:) :: XAREA=>NULL()
LOGICAL, POINTER, DIMENSION(:,:) :: GMASK=>NULL() 
!
CONTAINS

SUBROUTINE TRIP_GRID_GOTO_MODEL(KFROM, KTO)
INTEGER, INTENT(IN) :: KFROM, KTO
!
! Save current state for allocated arrays
TRIP_GRID_MODEL(KFROM)%XGRID_TRIP=>XGRID_TRIP
TRIP_GRID_MODEL(KFROM)%XAREA=>XAREA
TRIP_GRID_MODEL(KFROM)%GMASK=>GMASK
!
! Current model is set to model KTO
XGRID_TRIP=>TRIP_GRID_MODEL(KTO)%XGRID_TRIP
XAREA=>TRIP_GRID_MODEL(KTO)%XAREA
GMASK=>TRIP_GRID_MODEL(KTO)%GMASK
!
END SUBROUTINE TRIP_GRID_GOTO_MODEL

END MODULE MODD_TRIP_GRID_n
