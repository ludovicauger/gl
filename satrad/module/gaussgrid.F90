!--------------------------------------------------------------------------

! Module to encapsulate the knowledge of the gaussian grid needed by
! BUFR grid pre-screening (but completely independent of that).

! 01-Aug-2007  Alan Geer   First version, for BUFR grid pre-screening

!--------------------------------------------------------------------------

MODULE GAUSSGRID

USE PARKIND1,      ONLY: JPIM, JPRB
USE YOMLUN_IFSAUX, ONLY: NULERR 

IMPLICIT NONE

TYPE YGRID  ! Information on the gaussian grid layout
  INTEGER (KIND=JPIM) :: INLATS, INPTS
  INTEGER (KIND=JPIM), POINTER :: INLONS(:)
  REAL    (KIND=JPRB), POINTER :: ZLAT(:)
END TYPE

CONTAINS

!--------------------------------------------------------------------------
! Determine the gaussian grid parameters. This relies on functions from 
! EMOSLIB.
   
! Inputs
!   KTRUNC  - spectral truncation number, e.g. 799

! Outputs
!   YD_GRID - parameters of gaussian grid
 
! Storage is ALLOCATED in YD_GRID which must be deallocated at the 
! end of play by calling ENDGRID
!--------------------------------------------------------------------------

SUBROUTINE GETGRID( KTRUNC, YD_GRID)

INTEGER(KIND=JPIM), INTENT(IN)  :: KTRUNC 
TYPE(YGRID),        INTENT(OUT) :: YD_GRID

! Interface to EMOSLIB function for generating gaussian grids
! Allow space for a grid of up to twice the number of latitudes
! as the truncation - this should be lots more than needed.
INTEGER(KIND=JPIM), EXTERNAL :: HSP2GG   
INTEGER(KIND=JPIM)           :: IGAUSS, IPTS((KTRUNC+1)*2), ISIZE, IRET
REAL(KIND=JPRB)              :: ZLATS((KTRUNC+1)*2)

! Generate the appropriate gaussian grid
IRET = HSP2GG( KTRUNC, IGAUSS, IPTS, ZLATS, ISIZE)

IF ( (IRET /= 0) .OR. (MINVAL(ZLATS(1:IGAUSS*2)) < -90.0_JPRB) .OR. &
  &  (MAXVAL(ZLATS(1:IGAUSS*2)) > 90.0_JPRB) ) THEN

  IF (IRET == 1) THEN 

    WRITE(NULERR,'(A,I0)') 'Unrecognised spectral truncation: ', KTRUNC

  ELSE IF (IRET == 2) THEN 

    WRITE(NULERR,*) 'Failed trying to generate a gaussian grid.'

  ELSE

    WRITE(NULERR,*) 'Interface to EMOSLIB function HSP2GG failed. This may happen'
    WRITE(NULERR,*) 'if the R32 rather than R64 version of EMOSLIB is linked.'

  ENDIF

  CALL EXIT(4)

ENDIF

! Number of latitudes
YD_GRID%INLATS = IGAUSS*2  

! Allocate storage
ALLOCATE( YD_GRID%ZLAT( YD_GRID%INLATS), YD_GRID%INLONS( YD_GRID%INLATS) )

YD_GRID%INPTS     = ISIZE                   ! Total number of points in grid
YD_GRID%INLONS(:) = IPTS(1:YD_GRID%INLATS)  ! Number of lon points at each lat
YD_GRID%ZLAT(:)   = ZLATS(1:YD_GRID%INLATS) ! Latitude in degrees

END SUBROUTINE

!--------------------------------------------------------------------------
!
! Deallocates storage used in the gaussian grid type. 
!
!--------------------------------------------------------------------------

SUBROUTINE ENDGRID( YD_GRID)

TYPE(YGRID), INTENT(INOUT) :: YD_GRID

! Deallocate storage
DEALLOCATE(YD_GRID%ZLAT, YD_GRID%INLONS)

END SUBROUTINE

!--------------------------------------------------------------------------
! Determine the longitude on the gaussian grid. There is no point keeping 
! this info in a very large array; instead generate it when needed.
  
! Inputs
!   YD_GRID     - structure containing the GRID setup
!   KLON, KLAT  - the grid index

! Returns       - longitude in degrees
!---------------------------------------------------------------------------

FUNCTION GAUSSLON( YD_GRID, KLAT, KLON)

TYPE(YGRID), INTENT (IN) :: YD_GRID

REAL    (KIND=JPRB) :: GAUSSLON
INTEGER (KIND=JPIM), INTENT(IN) :: KLAT, KLON

!
GAUSSLON = 360.0_JPRB*(KLON-1)/YD_GRID%INLONS(KLAT)

END FUNCTION

!--------------------------------------------------------------------------
! Determine the index within a packed 1-dimensional array representing the 
! gaussian grid.
  
! Inputs
!   YD_GRID     - structure containing the GRID setup
!   KLON, KLAT  - separate lon and lat indices on the gaussian grid

! Returns       - index within a 1D array representing the gaussian grid
!--------------------------------------------------------------------------

FUNCTION GAUSSINDEX( YD_GRID, KLAT, KLON)

TYPE(YGRID), INTENT (IN) :: YD_GRID
INTEGER (KIND=JPIM), INTENT(IN) :: KLAT, KLON

INTEGER (KIND=JPIM) :: GAUSSINDEX

IF ( KLAT > 0 ) THEN
  GAUSSINDEX = SUM( YD_GRID%INLONS(1:KLAT-1) )
ELSE
  GAUSSINDEX = 0
ENDIF  
GAUSSINDEX = GAUSSINDEX + KLON

END FUNCTION

!--------------------------------------------------------------------------
! Given a longitude and a latitude, return the indices of the closest point 
! on the gaussian grid
   
! Inputs
!   YD_GRID    - parameters of gaussian grid
!   PLAT, PLON - longitude and latitude in degrees

! Outputs
!   KGRIB_LAT, KGRIB_LON - indices on gaussian grid
 
!--------------------------------------------------------------------------

SUBROUTINE CLOSEST_GRIDPOINT( YD_GRID, PLAT, PLON, KGRIB_LAT, KGRIB_LON)

TYPE(YGRID),        INTENT(IN)  :: YD_GRID
REAL(KIND=JPRB),    INTENT(IN)  :: PLAT, PLON
INTEGER(KIND=JPIM), INTENT(OUT) :: KGRIB_LAT, KGRIB_LON

REAL    (KIND=JPRB), ALLOCATABLE :: ZDLAT(:)
INTEGER (KIND=JPIM) :: IMINLOC_RET(1)
REAL    (KIND=JPRB) :: ZDLON

! Find nearest latitude 
ALLOCATE( ZDLAT(YD_GRID%INLATS) )
ZDLAT(:) = ABS(PLAT - YD_GRID%ZLAT(:))
IMINLOC_RET = MINLOC(ZDLAT(:))
KGRIB_LAT = IMINLOC_RET(1) !* minloc annoyingly returns an array
DEALLOCATE( ZDLAT)

! Find nearest longitude, assuming equally spaced points starting at 0W
! The modulo gathers together points closest to the 0 longitude point.
ZDLON = 360.0_JPRB / YD_GRID%INLONS(KGRIB_LAT)
KGRIB_LON = 1 + MOD( NINT( PLON / ZDLON), YD_GRID%INLONS(KGRIB_LAT) )

END SUBROUTINE

END MODULE
