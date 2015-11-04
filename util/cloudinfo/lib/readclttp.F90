SUBROUTINE READCLTTP(CLTTP_HDF5, PCTT, PGRIDLAT, PGRIDLON, NGRIDSIZE)
CHARACTER*(*), INTENT(IN) :: CLTTP_HDF5
REAL, DIMENSION(:), INTENT(OUT) :: PCTT
REAL, DIMENSION(:), INTENT(IN)  :: PGRIDLAT, PGRIDLON
INTEGER, INTENT(IN) :: NGRIDSIZE
!
! Open HDF5 file with MSG cloud top temperatures
!
! Read size of pixel array
!
! Allocate local array with that size
!
! Read pixel array
!
! Close HDF5 file
!
! For each grid point:
!   1. Determine nearest pixel
!   2. Copy cloud top temperature of that pixel into PCTT
!
END SUBROUTINE READCLTTP
