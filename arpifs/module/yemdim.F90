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

!   NBZONG : half-difference between the size of inner and outer zone in y direction
!   NBZONL : half-difference between the size of inner and outer zone in y direction

!   NISNAX : zonal limit wavenumbers within the ellipse
!   NISMAX : meridional limit wavenumbers within the ellipse

INTEGER(KIND=JPIM) :: NSECPLG
INTEGER(KIND=JPIM) :: NEDOM
INTEGER(KIND=JPIM) :: NBZONG
INTEGER(KIND=JPIM) :: NBZONL
INTEGER(KIND=JPIM), ALLOCATABLE :: NISMAX(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: NISNAX(:)

!     ------------------------------------------------------------------
END MODULE YEMDIM
