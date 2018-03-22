SUBROUTINE READCLMSK(CLMSK_HDF5, PCOV, PGRIDLAT, PGRIDLON, PDELX, PDELY, KGRIDSIZE)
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
REAL, DIMENSION(KGRIDSIZE), INTENT(OUT) :: PCOV
REAL, DIMENSION(KGRIDSIZE), INTENT(IN)  :: PGRIDLAT, PGRIDLON
REAL, INTENT(IN)    :: PDELX, PDELY
INTEGER, INTENT(IN) :: KGRIDSIZE
!
! Local constants
!
CHARACTER*(*), PARAMETER :: DSET_NAME = "/CMa"
!
! Local variables
!
INTEGER :: IERROR, IPIXEL, ILINE, JGRID, NGRIDPOINTS
INTEGER(HID_T) :: FILE_ID, DSET_ID
INTEGER, DIMENSION(:,:), ALLOCATABLE :: NPIXEL_DATA
INTEGER(HSIZE_T), DIMENSION(2) :: NPIXEL_DIMS, MAXDIMS
!
PRINT*
PRINT*, 'READ THE MSG CLOUD MASK'
PRINT*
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
CALL H5SGET_SIMPLE_EXTENT_DIMS_F(DSET_ID, NPIXEL_DIMS, MAXDIMS, IERROR)
IF (IERROR < 0) CALL ABORT
PRINT*,'PIXEL ARRAY, 1ST DIMENSION:',NPIXEL_DIMS(1) &
      ,' 2ND DIMENSION:',NPIXEL_DIMS(2)
!
! Allocate a local array with those dimensions
!
ALLOCATE(NPIXEL_DATA(NPIXEL_DIMS(1), NPIXEL_DIMS(2)))
!
! Read pixel array (should type be H5T_NATIVE_CHARACTER, combined with
! ICHAR, to treat unsigned correctly ?)
!
CALL H5DREAD_F(DSET_ID, H5T_NATIVE_INTEGER_1, NPIXEL_DATA, NPIXEL_DIMS, IERROR)
IF (IERROR < 0) CALL ABORT
!
! This is actually an array of unsigned bytes, so ensure that the range of
! numbers -128 ... -1 is converted to 128 ... 255
!
WHERE(NPIXEL_DATA < 0) NPIXEL_DATA = NPIXEL_DATA + 256
!
PRINT*,'FIRST 10 VALUES OF PIXEL ARRAY:',NPIXEL_DATA(:10,1)
PRINT*,'LAST 10 VALUES OF PIXEL ARRAY:',NPIXEL_DATA(NPIXEL_DIMS(1),NPIXEL_DIMS(2)-9:)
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
! For each grid point:
!   1. Determine the pixel corresponding to the centre of the grid cell
!   2. Compute average cloud cover based on a 5 (lon) x 3 (lat)
!      array of pixels around that pixel.
!   3. Store result in PCOV at the grid point
!
NGRIDPOINTS = 0
!
DO JGRID = 1, KGRIDSIZE
!
! Determine pixel position / line number of this lat/lon pair
! Go to next grid point if no pixel found
!
   CALL CONVPD(-1, IPIXEL, ILINE, PGRIDLON(JGRID), PGRIDLAT(JGRID), IERROR)
   IF (IERROR /= 0) CYCLE
!
! The pixel position must be two positions from left and right side,
! one position from top or bottem line
!
   IF (IPIXEL < 3 .OR. IPIXEL > NPIXEL_DIMS(1) - 2) CYCLE
   IF (ILINE  < 2 .OR. ILINE  > NPIXEL_DIMS(2) - 1) CYCLE
!
! Set the cloud cover.
!
   PCOV(JGRID) = SUM(NPIXEL_DATA(IPIXEL-2:IPIXEL+2,ILINE-1:ILINE+1)) / 15.
!
   NGRIDPOINTS = NGRIDPOINTS + 1
!
ENDDO
!
PRINT*, NGRIDPOINTS, ' GRID POINTS COVERED,', NGRIDPOINTS * 100. / KGRIDSIZE, ' %'
!
END SUBROUTINE READCLMSK
