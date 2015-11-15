SUBROUTINE READCLTTP(CLTTP_HDF5, PCTT, PGRIDLAT, PGRIDLON, PDELX, PDELY, KGRIDSIZE)
!
! Determine cloud top temperature from MSG cloud top data
!
!    Algorithm:      Sibbo van der Veen, KNMI
!    Implementation: Toon Moene, KNMI, 2015
!
! Use HDF5 Module
!
USE HDF5
!
IMPLICIT NONE
!
! Arguments
!
CHARACTER*(*), INTENT(IN) :: CLTTP_HDF5
REAL, DIMENSION(KGRIDSIZE), INTENT(OUT) :: PCTT
REAL, DIMENSION(KGRIDSIZE), INTENT(IN)  :: PGRIDLAT, PGRIDLON
REAL, INTENT(IN)    :: PDELX, PDELY
INTEGER, INTENT(IN) :: KGRIDSIZE
!
! Local constants
!
CHARACTER*(*), PARAMETER :: DSET_NAME = "/image5/image_data"
!
! Local variables
!
INTEGER :: IERROR, JGRID, IPIXEL, ILINE, NGRIDPOINTS
INTEGER(HID_T) :: FILE_ID, DSET_ID
INTEGER, DIMENSION(:,:), ALLOCATABLE :: NPIXEL_DATA
INTEGER(HSIZE_T), DIMENSION(2) :: NPIXEL_DIMS, MAXDIMS
!
PRINT*
PRINT*, 'READ MSG CLOUD TOP TEMPERATURE'
PRINT*
!
! Initialize the Fortran HDF5 interface
!
CALL H5OPEN_F(IERROR)
IF (IERROR < 0) CALL ABORT
!
! Open HDF5 file with MSG cloud top temperatures
!
CALL H5FOPEN_F(CLTTP_HDF5, H5F_ACC_RDONLY_F, FILE_ID, IERROR)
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
! Read pixel array
!
CALL H5DREAD_F(DSET_ID, H5T_NATIVE_INTEGER_2, NPIXEL_DATA, NPIXEL_DIMS, IERROR)
IF (IERROR < 0) CALL ABORT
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
! For each pixel:
!   1. Determine nearest grid point
!   2. Interpolate cloud top temperature of a 5x3 pixel rectangle average
!      into PCTT at that point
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
   PCTT(JGRID) = MAX(SUM(NPIXEL_DATA(IPIXEL-2:IPIXEL+2,ILINE-1:ILINE+1))/15, 19320) / 100.
!
   NGRIDPOINTS = NGRIDPOINTS + 1
!
ENDDO
!
PRINT*, NGRIDPOINTS, ' GRID POINTS COVERED,', NGRIDPOINTS * 100. / KGRIDSIZE,' %'
!
END SUBROUTINE READCLTTP
