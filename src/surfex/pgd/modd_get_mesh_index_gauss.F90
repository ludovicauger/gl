!     ##########################
MODULE MODD_GET_MESH_INDEX_GAUSS
!     ##########################
!
!!****  *MODD_GRID_GAUSS - declaration of Gauss grid characteristics for
!                          routine get_mesh_index_gauss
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
!!	V. Masson    *Meteo France*
!!
!!    MODIFICATIONS
!!    -------------
!!      Original       10/2006
!
!*       0.   DECLARATIONS
!             ------------
!
INTEGER                           :: NNLATI   ! number of pseudo-latitudes
INTEGER, DIMENSION(:), ALLOCATABLE:: NNLOPA   ! number of pseudo-longitudes
!                                             ! on each pseudo-latitude circle
REAL                              :: XLAPO    ! latitude  of the rotated pole (deg)
REAL                              :: XLOPO    ! longitude of the rotated pole (deg)
REAL                              :: XCODIL   ! stretching factor
!
REAL, DIMENSION(:), ALLOCATABLE   :: XXCEN    ! pseudo-longitude of center of grid mesh
REAL, DIMENSION(:), ALLOCATABLE   :: XYCEN    ! pseudo-latitude  of center of grid mesh
REAL, DIMENSION(:), ALLOCATABLE   :: XXINF    ! pseudo-longitude western   limit of grid mesh
REAL, DIMENSION(:), ALLOCATABLE   :: XXSUP    ! pseudo-longitude eastern   limit of grid mesh
REAL, DIMENSION(:), ALLOCATABLE   :: XYINF    ! pseudo-latitude  southern  limit of grid mesh
REAL, DIMENSION(:), ALLOCATABLE   :: XYSUP    ! pseudo-latitude  northern  limit of grid mesh
!
END MODULE MODD_GET_MESH_INDEX_GAUSS
