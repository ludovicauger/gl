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
INTEGER :: IERROR, NEAREST, JX, JY, NPIXELS
INTEGER(HID_T) :: FILE_ID, DSET_ID
INTEGER, DIMENSION(:,:), ALLOCATABLE :: NPIXEL_DATA
INTEGER(HSIZE_T), DIMENSION(2) :: NPIXEL_DIMS, MAXDIMS
REAL :: ZLAT, ZLON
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
! For each pixel:
!   1. Determine the grid point corresponding to the pixel
!   2. Compute average cloud cover based on a 5 (lon) x 3 (lat)
!      array of pixels around that pixel.
!   3. Store result in PCOV at the grid point
!
NPIXELS = 0
!
DO JX = 3, NPIXEL_DIMS(1) - 2
   DO JY = 2, NPIXEL_DIMS(2) - 1
!
! Determine latitude / longitude position of this pixel
!
      CALL CONVPD(1, JX, JY, ZLON, ZLAT, IERROR)
      IF (IERROR /= 0) THEN
         WRITE(0,*) 'CONVPD ERROR:', IERROR
         CALL ABORT
      ENDIF
!
! Determine if pixel position is inside model grid
!
      NEAREST = MINLOC((PGRIDLAT - ZLAT)**2 + (PGRIDLON - ZLON)**2, DIM=1)
!
! If the nearest grid point is more than half a grid cell away,
! this indicates the geolocation of the pixel is outside of the model grid.
! In that case we continue with the next pixel.
!
      IF ((PGRIDLAT(NEAREST) - ZLAT)**2 + (PGRIDLON(NEAREST) - ZLON)**2 &
        > 1.1 * (PDELX**2 + PDELY**2) / 4.) CYCLE
!
! Set the cloud cover.
!
      PCOV(NEAREST) = SUM(NPIXEL_DATA(JX-2:JX+2,JY-1:JY+1)) / 15.
!
      NPIXELS = NPIXELS + 1
!
   ENDDO
ENDDO
!
PRINT*, NPIXELS, ' PIXELS PROCESSED'
!
END SUBROUTINE READCLMSK
