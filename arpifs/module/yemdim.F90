MODULE YEMDIM

USE PARKIND1, ONLY : JPIM

USE PERDIM,   ONLY : JPN1SP

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Dimensions of model working arrays (YEMDIM)

!   NSECPLG:   dimension for the Laplace operator

!   NEDOM   : key: options for file ALADIN :
!                        -1 --- Gridpoint file
!                         1 --- Spectral file (Aladin standard)

!*    Width of coupling/relaxation belts

!   NBZONG :   the half-difference between the size of inner and outer
!              zone in y direction
!   NBZONL :   the half-difference between the size of inner and outer
!              zone in y direction

!*    Number of the lateral boundary variables

!   the following two parameters are obsolete since gmv/gfl (CF)
!   NG2D3   : number of 2D lateral boundary variables
!   NG3D3   : number of 3D lateral boundary variables

!   NGALFU  : maximum number of fundamental coupled variables
!   NGALEF  : number of different coupling function alpha

!*   Logical for coupling and biperiodicisation
!    LECOBI : logical for coupling and biperiodicisation
!             It is true if NBZONL ne 0 or NBZONG ne 0
!             or NDLUXG ne NDLON or NDGUXG ne NDGL

!    NISNAX : zonal limit wavenumbers within the ellipse
!    NISMAX : meridional limit wavenumbers within the ellipse

INTEGER(KIND=JPIM) :: NSECPLG
INTEGER(KIND=JPIM) :: NBZONG
INTEGER(KIND=JPIM) :: NBZONL
INTEGER(KIND=JPIM) :: NGALFU
INTEGER(KIND=JPIM) :: NGALEF
INTEGER(KIND=JPIM) :: NEDOM
LOGICAL :: LECOBI

INTEGER(KIND=JPIM), ALLOCATABLE :: NISMAX(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NISNAX(:)

!     ------------------------------------------------------------------
END MODULE YEMDIM
