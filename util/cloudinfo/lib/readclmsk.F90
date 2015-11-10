SUBROUTINE READCLMSK(CLMSK_HDF5, PMSK, PGRIDLAT, PGRIDLON, NGRIDSIZE)
!
! Determine cloud cover from MSG cloud mask data
!
!   Algorithm:      Sibbo van der Veen, KNMI
!   Implementation: Toon Moene, KNMI, 2015
!
! Use HDF5 Module
!
USE HDF5
!
IMPLICIT NONE
!
! Arguments
!
CHARACTER*(*), INTENT(IN) :: CLMSK_HDF5
REAL, DIMENSION(:), INTENT(OUT) :: PMSK
REAL, DIMENSION(:), INTENT(IN)  :: PGRIDLAT, PGRIDLON
INTEGER, INTENT(IN) :: NGRIDSIZE
!
! Local constants
!
CHARACTER*(*), PARAMETER :: DSET_NAME = "/CMa"
!
! Local variables
!
INTEGER :: IERROR
INTEGER(HID_T) :: FILE_ID, DSET_ID
INTEGER, DIMENSION(:,:), ALLOCATABLE :: PIXEL_DATA
INTEGER(HSIZE_T), DIMENSION(2) :: PIXEL_DIMS, MAXDIMS
!
! Initialize the Fortran HDF5 interface
!
CALL H5OPEN_F(IERROR)
IF (IERROR < 0) CALL ABORT
!
! Open HDF5 file with MSG cloud top temperatures
!
CALL H5FOPEN_F(CLMSK_HDF5, H5F_ACC_RDONLY_F, FILE_ID, IERROR)
IF (IERROR < 0) CALL ABORT
!
! Open the dataset in the file
!
CALL H5DOPEN_F(FILE_ID, DSET_NAME, DSET_ID, IERROR)
IF (IERROR < 0) CALL ABORT
!
! Read the dimensions of the pixel array
!
CALL H5SGET_SIMPLE_EXTENT_DIMS_F(DSET_ID, PIXEL_DIMS, MAXDIMS, IERROR)
IF (IERROR < 0) CALL ABORT
PRINT*,'PIXEL ARRAY, 1ST DIMENSION:',PIXEL_DIMS(1) &
      ,' 2ND DIMENSION:',PIXEL_DIMS(2)
!
! Allocate a local array with those dimensions
!
ALLOCATE(PIXEL_DATA(PIXEL_DIMS(1), PIXEL_DIMS(2)))
!
! Read pixel array (should type be H5T_NATIVE_CHARACTER, combined with
! ICHAR, to treat unsigned correctly ?)
!
CALL H5DREAD_F(DSET_ID, H5T_NATIVE_INTEGER_1, PIXEL_DATA, PIXEL_DIMS, IERROR)
IF (IERROR < 0) CALL ABORT
PRINT*,'FIRST 10 VALUES OF PIXEL ARRAY:',PIXEL_DATA(:10,1)
PRINT*,'LAST 10 VALUES OF PIXEL ARRAY:',PIXEL_DATA(PIXEL_DIMS(1),PIXEL_DIMS(2)-10:)
!
! Close the dataset
!
CALL H5DCLOSE_F(DSET_ID, IERROR)
IF (IERROR < 0) CALL ABORT
!
! Close HDF5 file
!
CALL H5FCLOSE_F(FILE_ID, IERROR)
IF (IERROR < 0) CALL ABORT
!
! Close the Fortran HDF5 interface
!
CALL H5CLOSE_F(IERROR)
IF (IERROR < 0) CALL ABORT
!
! For each pixel:
!   1. Determine the grid point corresponding to the pixel
!   2. Compute average cloud cover based on a 5 (lon) x 3 (lat)
!      array of pixels around that pixel.
!   3. Store result in PMSK at the grid point
!
END SUBROUTINE READCLMSK
