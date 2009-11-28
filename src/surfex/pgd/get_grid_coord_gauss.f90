!     ###############################################
      SUBROUTINE GET_GRID_COORD_GAUSS(KGRID_PAR,KL,PGRID_PAR,PLON_XY,PLAT_XY)
!     ###############################################
!
!!****  *GET_GRID_COORD_GAUSS* - gets pseudo longitude LON_XY and 
!                                pseudo-latitude LAT_XY of the grid points
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!
!!    MODIFICATIONS
!!    -------------
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
USE MODE_GRIDTYPE_GAUSS
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER,                    INTENT(IN)  :: KGRID_PAR  ! size of PGRID_PAR
INTEGER,                    INTENT(IN)  :: KL         ! number of points
REAL, DIMENSION(KGRID_PAR), INTENT(IN)  :: PGRID_PAR  ! parameters defining this grid
REAL, DIMENSION(KL),        INTENT(OUT) :: PLON_XY    ! pseudo-latitude  (deg)
REAL, DIMENSION(KL),        INTENT(OUT) :: PLAT_XY    ! pseudo-longitude (deg)
!
!*       0.2   Declarations of local variables
!              -------------------------------
!
REAL    :: ZLAPO   ! latitude  of the rotated pole (deg)
REAL    :: ZLOPO   ! longitude of the rotated pole (deg)
REAL    :: ZCODIL  ! stretching factor (must be greater than or equal to 1)
!
!---------------------------------------------------------------------------
!
!*       1.    Gets latitudes and longitudes
!              -----------------------------
!
CALL GET_GRIDTYPE_GAUSS(PGRID_PAR,PLAPO=ZLAPO,PLOPO=ZLOPO,PCODIL=ZCODIL, &
                        PLAT_XY=PLAT_XY,PLON_XY=PLON_XY)
!
!---------------------------------------------------------------------------
!
END SUBROUTINE GET_GRID_COORD_GAUSS
