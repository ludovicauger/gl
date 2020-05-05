SUBROUTINE ATLAS_READ(KUNIT,CDFILE,KIOMASTER,GRID_ATLAS,LDABORT)
! Purpose :
! -------
!   *ATLAS_READ* : Load a given emissivity atlas file into PATLAS

! Interface :
! ---------
!   *CALL* ATLAS_READ(KUNIT,CDFILE,KIOMASTER,PATLAS,LDABORT)

! Input :
! -----
!   KUNIT     : Unit used to read the atlas file in
!   CDFILE    : Name of the atlas file to read in
!   KIOMASTER : Number of the MPI task that will read the file
!   LDABORT   : Whether to abort or not if it fails
!   GRID_ATLAS: Grid description

! Output :
! ------
!   GRID_ATLAS: Grid description, atlas and index

! Externals :
! ---------
!   None.

! Method :
! ------
!   1. The file is read by task number KIOMASTER: first we attempt to read a
!   binary file (.BIN extension), as a fallback we try to read an ASCII file
!   2. If needed, generate the index used to map each grid point to the
!   appropriate line in the PATLAS array
!
!   Atlas file format description:
!   ------------------------------
!
!   n_cols(INTEGER) n_rows(INTEGER)
!   f_lat(REAL) f_lon(REAL)
!   d_lat(REAL) d_lon(REAL)
!   data(REAL) data(REAL) data(REAL) ...
!   ...
!
!   n_cols  : Number of columns of the atlas (i.e number of columns of the lines 
!             ranging from the 4th to the end of the file)
!   n_rows  : Number of rows of the atlas (i.e total number of lines of the file
!             minus the 3 header lines)
!   f_lat   : First latitude of the atlas grid (i.e MIN(lat), e.g -89.875 for
!             a grid at resolution 0.25 x 0.25)
!   f_lon   : First longitude of the atlas grid (i.e MIN(lon), e.g -179.750 for
!             a grid at resolution 0.25 x 0.25)
!   d_lat   : Atlas grid resolution in the latitude direction
!   d_lon   : Atlas grid resolution in the longitude direction
!
!   The n_rows lines starting from line 4 to the end of the file contain the
!   atlas data. Each of these lines should have n_cols columns.
!
!   Both d_lat and d_lon can be 0: In this case the grid index (used to speed 
!   up the interpolation to the observation location) is not computed.
!
!   d_lat can be > 0 and d_lon == 0: In this case the grid index is computed but
!   only in the lattitudinal direction. In such a case the data in the file have
!   to be sorted in ascending lattitudes.
!
!   f_lat and f_lon can be -999: In this case, the smallest latitude and
!   longitude and the bigest latitude and longitude are computed from the 
!   atlas data. Consequently, the grid index is allocated at the appropriate
!   size. f_lat and f_lon should be set to -999 for limited area atlases.
!
!   If valid d_lat, d_lon, f_lat, and f_lon are provided, the index
!   is automatically computed at the end of this subroutine. In such a case, the
!   two first to columns of the atlas data must respectively be the longitude and 
!   the latitude.

! Reference :
! ---------
!   None.

! Author :
! ------
!   31-Jul-2012 Meunier Louis-Francois  *METEO-FRANCE*

! Modifications :
! -------------
!   05-Mar-2012 LF Meunier   Handle grid index for limited area atlases (f_lat,
!                            f_lon can be -999)

! End Modifications
! ----------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM,   JPRB
USE YOMEMIS  , ONLY : ATLAS_GRIDDEF
!INTF_OFF
USE YOMHOOK  , ONLY : LHOOK,  DR_HOOK
USE YOMANCS  , ONLY : RMDI
USE YOMMP0   , ONLY : MYPROC, NPROC

! ----------------------------------------------------------------------------

!INTF_ON
IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN)  :: KUNIT
CHARACTER(LEN=*), INTENT(IN)    :: CDFILE
INTEGER(KIND=JPIM), INTENT(IN)  :: KIOMASTER
LOGICAL, INTENT(IN)             :: LDABORT

TYPE(ATLAS_GRIDDEF), INTENT(INOUT)  :: GRID_ATLAS
!INTF_END

! ----------------------------------------------------------------------------

REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
REAL(KIND=JPRB)                 :: GRID_BOUNDS_MIN(2), GRID_BOUNDS_MAX(2)
CHARACTER(LEN=LEN(CDFILE)+4)    :: CLFILE
LOGICAL                         :: LLFILEOK = .FALSE.
LOGICAL                         :: LLGRID = .FALSE.
INTEGER(KIND=JPIM)              :: IIOTASK, JEMIS, JLAT, JLON

! ----------------------------------------------------------------------------

#include "abor1.intfb.h"

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_READ',0,ZHOOK_HANDLE)

! ----------------------------------------------------------------------------

!* 1.  Read the file in

!*  1.1 Check the task number

IF ( KIOMASTER > NPROC ) THEN
  IIOTASK = MOD(KIOMASTER,NPROC) + 1
ELSE
  IIOTASK = KIOMASTER
ENDIF

IF ( MYPROC == IIOTASK ) THEN

!*  1.2 Attempt to read a binary file

  WRITE(CLFILE, FMT='(A,".BIN")') TRIM(CDFILE)
  INQUIRE( FILE = TRIM(CLFILE), EXIST = LLFILEOK)

  IF( LLFILEOK ) THEN
#ifdef LITTLE_ENDIAN
    OPEN(KUNIT,STATUS='OLD',FILE=TRIM(CLFILE),ACTION='READ', &
     & FORM='UNFORMATTED',CONVERT='big_endian')
#else
    OPEN(KUNIT,STATUS='OLD',FILE=TRIM(CLFILE),ACTION='READ',FORM='UNFORMATTED')
#endif
    READ(KUNIT) GRID_ATLAS%n_cols,GRID_ATLAS%n_rows
    READ(KUNIT) GRID_ATLAS%f_lat_0,GRID_ATLAS%f_lon_0
    READ(KUNIT) GRID_ATLAS%d_lat,GRID_ATLAS%d_lon
    ALLOCATE(GRID_ATLAS%atlas(GRID_ATLAS%n_cols,GRID_ATLAS%n_rows))
    READ(KUNIT) GRID_ATLAS%atlas
    CLOSE(KUNIT)
  ENDIF

!*  1.3 Attempt to read an ascii file

  IF ( .NOT. LLFILEOK ) THEN

    WRITE(CLFILE, FMT='(A,".DAT")') TRIM(CDFILE)
    INQUIRE( FILE = TRIM(CLFILE), EXIST = LLFILEOK)

    IF( LLFILEOK ) THEN
      OPEN(KUNIT,STATUS='OLD',FILE=TRIM(CLFILE),ACTION='READ')
      READ(KUNIT,*) GRID_ATLAS%n_cols,GRID_ATLAS%n_rows
      READ(KUNIT,*) GRID_ATLAS%f_lat_0,GRID_ATLAS%f_lon_0
      READ(KUNIT,*) GRID_ATLAS%d_lat,GRID_ATLAS%d_lon
      ALLOCATE(GRID_ATLAS%atlas(GRID_ATLAS%n_cols,GRID_ATLAS%n_rows))
      READ(KUNIT,*) GRID_ATLAS%atlas
      CLOSE(KUNIT)
    ENDIF

  ENDIF


  IF ( .NOT. LLFILEOK ) THEN

!*  1.4 Abort only if the atlas is realy needed
    IF ( LDABORT ) THEN
      CALL ABOR1('ATLAS_READ: FILE NOT FOUND')
    ENDIF

    GRID_ATLAS%n_cols = 0_JPIM
    GRID_ATLAS%n_rows = 0_JPIM

  ELSE

!* 2. Build the grid index

    LLGRID = (GRID_ATLAS%d_lat > 0._JPRB)

    IF (LLGRID) THEN

      IF (GRID_ATLAS%f_lat_0 > -900._JPRB .AND. GRID_ATLAS%f_lon_0 > -900._JPRB) THEN
        ! Global grid dimensions
        GRID_ATLAS%f_lat = GRID_ATLAS%f_lat_0
        GRID_ATLAS%f_lon = GRID_ATLAS%f_lon_0
        GRID_ATLAS%n_lat = CEILING((90._JPRB-GRID_ATLAS%f_lat)/GRID_ATLAS%d_lat)
        GRID_ATLAS%n_lon = NINT(360._JPRB/GRID_ATLAS%d_lon)
      ELSE
        ! Compute the dimensions of the grid
        GRID_BOUNDS_MIN = MINVAL(GRID_ATLAS%atlas(1:2,:),DIM=2)
        GRID_BOUNDS_MAX = MAXVAL(GRID_ATLAS%atlas(1:2,:),DIM=2)
        GRID_ATLAS%f_lon = GRID_BOUNDS_MIN(1)
        GRID_ATLAS%f_lat = GRID_BOUNDS_MIN(2)
        IF (GRID_ATLAS%d_lon > 0._JPRB) THEN
          GRID_ATLAS%n_lon = NINT((GRID_BOUNDS_MAX(1)-GRID_BOUNDS_MIN(1)) / &
                                  & GRID_ATLAS%d_lon) + 1
        ENDIF
        GRID_ATLAS%n_lat = NINT((GRID_BOUNDS_MAX(2)-GRID_BOUNDS_MIN(2)) / &
                                & GRID_ATLAS%d_lat) + 1
      ENDIF

      ! Index dimension for a partial index
      IF (GRID_ATLAS%d_lon <= 0._JPRB) THEN
        GRID_ATLAS%n_lon = 1_JPIM
      ENDIF

      ALLOCATE(GRID_ATLAS%index(GRID_ATLAS%n_lat,GRID_ATLAS%n_lon))
      GRID_ATLAS%index(:,:) = 0_JPIM

      IF (GRID_ATLAS%d_lon <= 0._JPRB) THEN
        ! Generate a latitude only index
        DO JEMIS=1,SIZE(GRID_ATLAS%atlas,2)
          JLAT = NINT((GRID_ATLAS%atlas(2,JEMIS)-GRID_ATLAS%f_lat) / GRID_ATLAS%d_lat) + 1
          JLAT = MAX(JLAT, 1_JPIM)
          JLAT = MIN(JLAT, GRID_ATLAS%n_lat)
          ! For a given latitude, record the index of the first element
          IF (GRID_ATLAS%index(JLAT,1_JPIM) == 0_JPIM) THEN
            GRID_ATLAS%index(JLAT,1_JPIM) = JEMIS
          ENDIF
        ENDDO
      
      ELSE
        ! Generate a full lat/lon index
        !CDIR NODEP
        DO JEMIS=1,SIZE(GRID_ATLAS%atlas,2)
          JLAT = NINT((GRID_ATLAS%atlas(2,JEMIS)-GRID_ATLAS%f_lat) / GRID_ATLAS%d_lat) + 1
          JLAT = MAX(JLAT, 1_JPIM)
          JLAT = MIN(JLAT, GRID_ATLAS%n_lat)
          JLON = NINT((GRID_ATLAS%atlas(1,JEMIS)-GRID_ATLAS%f_lon) / GRID_ATLAS%d_lon) + 1
          JLON = 1_JPIM + MODULO(JLON - 1_JPIM,GRID_ATLAS%n_lon)
          ! The nodep compiler directive imply that there is only one line
          ! for a given latitude (if not the result is unpredicatable)...
          GRID_ATLAS%index(JLAT,JLON) = JEMIS
        ENDDO
     
      ENDIF 

    ENDIF !LLGRID

  ENDIF

ENDIF ! MYPROC == IIOTASK

! ----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ATLAS_READ',1,ZHOOK_HANDLE)

END SUBROUTINE ATLAS_READ
