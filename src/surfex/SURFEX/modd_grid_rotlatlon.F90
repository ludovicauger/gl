!     ################
      MODULE MODD_GRID_ROTLATLON
!     ################
!
!!****  *MODD_GRID_ROTLATLON - declaration of rotated lat lon characteristics
!!
!!    PURPOSE
!!    -------
!     Used if CINGRID_TYPE = 'ROTLATLON'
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
!!      U, Andrae    *SMHI'
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       10/2007
!
!*       0.   DECLARATIONS
!             ------------
!
IMPLICIT NONE
!
INTEGER                            :: NRY      ! Number of points in Y-direction
INTEGER                            :: NRX      ! Number of points in X-direction
REAL                               :: XRILA1   ! Lat. (y) of first input point
REAL                               :: XRILO1   ! Lon. (x) of first input point
REAL                               :: XRILA2   ! Lat. (y) of last input point
REAL                               :: XRILO2   ! Lon. (x) of last input point
REAL                               :: XRLAP    ! Latitude of rotated pole
REAL                               :: XRLOP    ! Longitude of rotated pole
REAL                               :: XRDY     ! Grid distance in Y-direction in degrees, NB: negative if XRILA2 < XRILA1
REAL                               :: XRDX     ! Grid distance in X-direction in degrees, NB: negative if XRILO2 < XRILO1
!
LOGICAL                            :: LRROTPOLE! .TRUE. if pole is rotated

END MODULE MODD_GRID_ROTLATLON

