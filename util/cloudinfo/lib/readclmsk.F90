SUBROUTINE READCLMSK(CLMSK_HDF5, PMSK, PGRIDLAT, PGRIDLON, NGRIDSIZE)
CHARACTER*(*), INTENT(IN) :: CLMSK_HDF5
REAL, DIMENSION(:), INTENT(OUT) :: PMSK
REAL, DIMENSION(:), INTENT(IN)  :: PGRIDLAT, PGRIDLON
INTEGER, INTENT(IN) :: NGRIDSIZE
!
! Open HDF5 file with MSG cloud mask info
!
! Determine size of the pixel array
!
! Allocate a local array with that size
!
! Read in the pixel array
!
! Close HDF5 file
!
! Loop over all grid points
!   1. Determine the pixel corresponding to the grid point
!   2. Compute average cloud cover based on a 5 (lon) x 3 (lat)
!      array of pixels around that pixel.
!   3. Store result in PMSK
!
END SUBROUTINE READCLMSK
