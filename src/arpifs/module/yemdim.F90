MODULE YEMDIM

USE PARKIND1, ONLY : JPIM

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Dimensions of model working arrays (YEMDIM)

!   NSECPLG: dimension for the Laplace operator

!   NEDOM  : key: options for file ALADIN :
!                        -1 --- Gridpoint file
!                         1 --- Spectral file (Aladin standard)

!*    Width of coupling/relaxation belts

!   NBZONY : half-difference between the size of inner and outer zone in y direction
!   NBZONX : half-difference between the size of inner and outer zone in x direction

!   NNOEXTZX : Number of points of the extension zone in X direction 
!               eliminated from the grid-point representation
!   NNOEXTZY : Number of rows in Y direction eliminated from 
!               the grid-point representation

!   NISNAX : zonal limit wavenumbers within the ellipse
!   NISMAX : meridional limit wavenumbers within the ellipse

INTEGER(KIND=JPIM) :: NSECPLG
INTEGER(KIND=JPIM) :: NEDOM
INTEGER(KIND=JPIM) :: NBZONY
INTEGER(KIND=JPIM) :: NBZONX
INTEGER(KIND=JPIM) :: NBIPINCIX
INTEGER(KIND=JPIM) :: NBIPINCIY
INTEGER(KIND=JPIM) :: NNOEXTZY
INTEGER(KIND=JPIM) :: NNOEXTZX
INTEGER(KIND=JPIM), ALLOCATABLE :: NISMAX(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NISNAX(:)

LOGICAL :: LBIPINCI

!     ------------------------------------------------------------------
END MODULE YEMDIM
