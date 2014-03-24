!--------------------------------------------------------------------------

! Module to encapsulate the knowledge of the gaussian grid needed by
! BUFR grid pre-screening (but completely independent of that).

! 01-Aug-2007  Alan Geer   First version, for BUFR grid pre-screening
! 11-Jul-2008  Alan Geer   Superobbing version

!--------------------------------------------------------------------------

MODULE GAUSSGRID

USE PARKIND1,      ONLY: JPIM, JPRB
USE YOMLUN_IFSAUX, ONLY: NULERR 

IMPLICIT NONE

TYPE YGRID  ! Information on the gaussian grid layout
  INTEGER (KIND=JPIM) :: INLATS, INPTS
  INTEGER (KIND=JPIM), POINTER :: INLONS(:)
  REAL    (KIND=JPRB), POINTER :: ZLAT(:)
  REAL    (KIND=JPRB), POINTER :: ZDLON(:)
  REAL    (KIND=JPRB), POINTER :: ZFIRSTLON(:)
END TYPE

REAL (KIND=JPRB), ALLOCATABLE, PRIVATE :: MZDLAT(:)

CONTAINS

!--------------------------------------------------------------------------
! Determine the gaussian grid parameters. This relies on functions from 
! EMOSLIB.
!
! It is also possible to subsample the gaussian grid, keeping only every 
! every Nthlat and Mth lon point 
   
! Inputs
!   KTRUNC  - spectral truncation number, e.g. 799

! Optional inputs
!   KLATTHIN       - keep only every Nth latitude pt on the gaussian grid
!   KLONTHIN       - keep only every Mth longitude pt on the gaussian grid

! Outputs
!   YD_GRID - parameters of gaussian grid
 
! Storage is ALLOCATED in YD_GRID which must be deallocated at the 
! end of play by calling ENDGRID
!--------------------------------------------------------------------------

SUBROUTINE GETGRID( KTRUNC, YD_GRID, KLATTHIN, KLONTHIN)

INTEGER(KIND=JPIM), INTENT(IN)  :: KTRUNC 
INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: KLATTHIN, KLONTHIN 
TYPE(YGRID),        INTENT(OUT) :: YD_GRID

! Interface to EMOSLIB function for generating gaussian grids
! Allow space for a grid of up to twice the number of latitudes
! as the truncation - this should be lots more than needed.
INTEGER(KIND=JPIM), EXTERNAL :: HSP2GG   
INTEGER(KIND=JPIM)           :: IGAUSS, IPTS((KTRUNC+1)*2), ISIZE, IRET
INTEGER(KIND=JPIM)           :: ISTAGGER, I, J, ILATTHIN, ILONTHIN
REAL(KIND=JPRB)              :: ZLATS((KTRUNC+1)*2)

! AJGDB hack because 4D-Var and EMOSLIB/HSP2GG have differing ideas
! on which grid to use with T255, and T95 don't exist. 
! EMOSLIB 371 upwards _should_ have these things fixed....
IF (KTRUNC == 255) THEN

  ! Force T255 -> N128 like in 4D-Var
  IGAUSS = 128
  CALL JGETGG( IGAUSS, 'R', ZLATS, IPTS, IRET)
  ISIZE = SUM(IPTS(1:IGAUSS*2))

ELSE IF (KTRUNC == 95) THEN

  ! T95 -> N48 
  IGAUSS = 48
  CALL JGETGG( IGAUSS, 'R', ZLATS, IPTS, IRET)
  ISIZE = SUM(IPTS(1:IGAUSS*2))

ELSE IF (KTRUNC == 42) THEN

  ! T42 -> N32
  IGAUSS = 32
  CALL JGETGG( IGAUSS, 'R', ZLATS, IPTS, IRET)
  ISIZE = SUM(IPTS(1:IGAUSS*2))

ELSE

! Generate the appropriate gaussian grid
IRET = HSP2GG( KTRUNC, IGAUSS, IPTS, ZLATS, ISIZE)

ENDIF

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

IF (PRESENT(KLATTHIN)) THEN
  ILATTHIN = KLATTHIN 
ELSE 
  ILATTHIN = 1 
ENDIF

! Number of latitudes
YD_GRID%INLATS = IGAUSS * 2 / ILATTHIN 

! Allocate storage
ALLOCATE( YD_GRID%ZLAT( YD_GRID%INLATS), YD_GRID%INLONS( YD_GRID%INLATS), &
  YD_GRID%ZFIRSTLON( YD_GRID%INLATS), YD_GRID%ZDLON( YD_GRID%INLATS) ,    &
  MZDLAT(YD_GRID%INLATS) )

IF ( .NOT. PRESENT(KLONTHIN) ) THEN 

  ! Normal gaussian grid
  YD_GRID%INPTS     = ISIZE                   ! Total number of points in grid
  YD_GRID%INLONS(:) = IPTS(1:YD_GRID%INLATS)  ! Number of lon points at each lat
  YD_GRID%ZLAT(:)   = ZLATS(1:YD_GRID%INLATS) ! Latitude in degrees
  YD_GRID%ZFIRSTLON(:) = 0.0_JPRB             ! First longitude is always 0W
  YD_GRID%ZDLON(:)  = 360.0_JPRB / YD_GRID%INLONS(1:YD_GRID%INLATS)           

ELSE

  ! Store a sub-sampled gaussian grid
  DO I = 1, IGAUSS * 2, ILATTHIN
    J = 1 + (I - 1)/ ILATTHIN

    IF ( ABS(KLONTHIN) <= IPTS(I) ) THEN

      ILONTHIN = KLONTHIN
      IF ( KLONTHIN < 0 ) THEN
        ISTAGGER = 1 
      ELSE 
        ISTAGGER = 0
      ENDIF

    ELSE

      ! Polar latitudes may have fewer longitude points than our subsampling frequency, which
      ! breaks the subsampling algorithm. Instead, just keep first point.
      ILONTHIN = IPTS(I)
      ISTAGGER = 0

    ENDIF

    YD_GRID%ZLAT(J)      = ZLATS(I) ! Latitude in degrees
    YD_GRID%ZDLON(J)     = ABS(ILONTHIN) * 360.0_JPRB / IPTS(I)   
    YD_GRID%INLONS(J)    = IPTS(I) / ABS(ILONTHIN) ! Reduced number of longitudes
    YD_GRID%ZFIRSTLON(J) = 0.0_JPRB + &
      & ISTAGGER * MOD (J, ABS(ILONTHIN)) * 360.0_JPRB / IPTS(I)

  ENDDO

  YD_GRID%INPTS = SUM(YD_GRID%INLONS)

ENDIF

END SUBROUTINE

!--------------------------------------------------------------------------
!
! Deallocates storage used in the gaussian grid type. 
!
!--------------------------------------------------------------------------

SUBROUTINE ENDGRID( YD_GRID)

TYPE(YGRID), INTENT(INOUT) :: YD_GRID

! Deallocate storage
DEALLOCATE(YD_GRID%ZLAT, YD_GRID%ZFIRSTLON, YD_GRID%ZDLON, &
  & YD_GRID%INLONS, MZDLAT )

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

GAUSSLON = YD_GRID%ZFIRSTLON(KLAT) + (KLON-1) * YD_GRID%ZDLON(KLAT)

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

INTEGER (KIND=JPIM) :: IMINLOC_RET(1)
REAL (KIND=JPRB)    :: ZSAFELON

! Find nearest latitude 
MZDLAT(:) = ABS(PLAT - YD_GRID%ZLAT(:))
IMINLOC_RET = MINLOC(MZDLAT(:))
KGRIB_LAT = IMINLOC_RET(1) !* minloc annoyingly returns an array

! Find nearest longitude, assuming equally spaced points:
! Try to make a positive longitude (0-360) even if PLON is negative and FIRSTLON is big and positive
ZSAFELON = MOD( PLON - YD_GRID%ZFIRSTLON(KGRIB_LAT) + 720.0_JPRB, 360.0_JPRB)
! Find index in grid (the modulo gathers together points closest to the first longitude point).
KGRIB_LON = 1 + MOD( NINT( ZSAFELON / YD_GRID%ZDLON(KGRIB_LAT)), YD_GRID%INLONS(KGRIB_LAT) )

END SUBROUTINE

END MODULE
