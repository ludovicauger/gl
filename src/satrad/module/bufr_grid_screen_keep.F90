!--------------------------------------------------------------------------
! Module to maintain the list of observations to be kept by
! BUFR_GRID_SCREEN, and providing functions that create it, 
! add to it and check if an observation is on it. It can also
! be used to calculate the mean of all observations at a grid 
! point.
!
! Currently the list is a based in a memory-intensive array of size 
! (grid points * timeslots * limit). Most of this is unused. 
! If memory becomes a problem, a more efficient approach would 
! use an intermediate lookup or hash table.

! 01-Aug-2007  Alan Geer     For BUFR grid pre-screening   
! 11-Jul-2008  Alan Geer     Superobbing version

!--------------------------------------------------------------------------

MODULE BUFR_GRID_SCREEN_KEEP

<<<<<<< HEAD
USE PARKIND1,      ONLY: JPIS, JPIM, JPRM, JPRB, JPRD
=======
USE PARKIND1,      ONLY: JPIS, JPIM, JPRM, JPRD
>>>>>>> mf-CY46T1_bf.02
USE YOMLUN_IFSAUX, ONLY: NULERR 
USE RTTOV_CONST,   ONLY: PI, DEG2RAD

IMPLICIT NONE

! Information on the observations we want to keep. Smaller
! integers and reals used where possible to save space.
TYPE YKEEP  
  INTEGER (KIND=JPIS) :: IINSTRUMENT ! Instrument idenitifier 
  INTEGER (KIND=JPIM) :: IMESSAGE    ! Coordinates in BUFR file
  INTEGER (KIND=JPIM) :: ISUBSET     ! Coordinates in BUFR file
  REAL    (KIND=JPRM) :: ZDISTANCE   ! Distance to grid point
END TYPE 

! Used in superobbing when averaging values 
TYPE YVALUES  
  REAL(KIND=JPRD), POINTER :: ZP(:)
  REAL(KIND=JPRD)          :: ZCARTESIAN(3)
  INTEGER(KIND=JPIS)       :: NMEANED
END TYPE 

TYPE(YKEEP),   ALLOCATABLE, PRIVATE :: YM_KEEP(:,:,:)
TYPE(YVALUES), ALLOCATABLE, PRIVATE :: YM_VALUES(:,:)

 ! Used by superobbing only

INTEGER(KIND = JPIM), PRIVATE :: MPTS, MTIMESLOT, MLIMIT, MMIN, MLPRESERVE_ORDER 

CONTAINS

!--------------------------------------------------------------------------
! Create a list of observations to keep: allocate storage and initialise
! distance to maximum possible.

! Inputs define the dimensions of the grid:

!  KPTS      - number of grid points (a single dimension 
!              representing 2D gaussian grid)
!  KTIMESLOT - number of timeslots
!  KLIMIT    - number of observations allowed per timeslot 
!  KMIN      - minimum no. of obs. per timeslot (used by superob only)

!--------------------------------------------------------------------------

SUBROUTINE BEGINKEEP( KPTS, KTIMESLOT, KLIMIT, KMIN)

INTEGER (KIND=JPIM), INTENT(IN) :: KPTS, KTIMESLOT, KLIMIT, KMIN

INTEGER (KIND=JPIM) :: ISTAT

! Allocate storage for the details of the observations we want to keep
ALLOCATE( YM_KEEP( KPTS, KTIMESLOT, KLIMIT), STAT=ISTAT )
IF ( ISTAT == 0 ) ALLOCATE( YM_VALUES( KPTS, KTIMESLOT), STAT=ISTAT )
IF ( ISTAT /= 0 ) THEN

  ! NB on the supercomputer, we'll be MEMKILLED before even reaching this point!
  WRITE(NULERR,*) 'BUFR_GRID_SCREEN_KEEP: Cannot allocate memory for keep array. Try increasing'
  WRITE(NULERR,*) 'job memory, or perhaps reducing array size, e.g. by increasing the timeslot length.'
  CALL EXIT(5)

ENDIF

! Initialise with a maximum distance to start with. 
YM_KEEP(:,:,:)%ZDISTANCE   = 1.0E20_JPRM
YM_KEEP(:,:,:)%IINSTRUMENT = -1 
YM_KEEP(:,:,:)%IMESSAGE    = 0
YM_KEEP(:,:,:)%ISUBSET     = 0 

YM_VALUES(:,:)%NMEANED     = 0
 
MPTS            = KPTS
MTIMESLOT       = KTIMESLOT
MLIMIT          = KLIMIT
MMIN            = KMIN

END SUBROUTINE

!--------------------------------------------------------------------------
! Deallocates storage after use
!--------------------------------------------------------------------------

SUBROUTINE ENDKEEP( )

DEALLOCATE( YM_KEEP, YM_VALUES )

END SUBROUTINE

!--------------------------------------------------------------------------
! Decide if a new observation should go on the keep list. This is 
! the place to add rules such as "prioritise instrument X" etc...

! Inputs:
!
!   KPT       - index on grid
!   KTIMESLOT - timeslot index
!   YD_NEW    - a new observation
!
!--------------------------------------------------------------------------

SUBROUTINE STORE_BEST( KPT, KTIMESLOT, YD_NEW)

INTEGER (KIND=JPIM), INTENT(IN) :: KPT, KTIMESLOT
TYPE(YKEEP),         INTENT(IN) :: YD_NEW

INTEGER (KIND=JPIM) :: IFIRSTMAX, I, IMAXLOC(1)

IF (KPT > MPTS .OR. KPT < 1 .OR. KTIMESLOT > MTIMESLOT .OR. KTIMESLOT < 1) THEN
  WRITE(NULERR,*) 'BUFR_GRID_SCREEN_KEEP - STORE_BEST: SUBSCRIPT OUT OF RANGE', &
     &  KPT, MPTS, KTIMESLOT, MTIMESLOT
  CALL EXIT(5)
ENDIF

IF (ANY( YM_KEEP( KPT, KTIMESLOT, : )%ZDISTANCE > YD_NEW%ZDISTANCE)) THEN

  ! Replace the most distant observation with the new observation 
  IMAXLOC = MAXLOC( YM_KEEP( KPT, KTIMESLOT, : )%ZDISTANCE )
  YM_KEEP( KPT, KTIMESLOT, IMAXLOC(1) ) = YD_NEW  

ENDIF

END SUBROUTINE

!-----------------------------------------------------------------------------
! Determine if an observation is on the keep list. Inputs as for FIND_BEST 

! Returns - TRUE if this observation is on the keep list, FALSE otherwise
!-----------------------------------------------------------------------------

FUNCTION KEEP_OBS( KPT, KTIMESLOT, YD_NEW)

INTEGER (KIND=JPIM), INTENT(IN) :: KPT, KTIMESLOT
TYPE (YKEEP),        INTENT(IN) :: YD_NEW

LOGICAL  :: KEEP_OBS

INTEGER (KIND=JPIM) :: IOBS

KEEP_OBS = .FALSE.

IF (KPT > MPTS .OR. KPT < 1 .OR. KTIMESLOT > MTIMESLOT .OR. KTIMESLOT < 1) THEN
  WRITE(NULERR,*) 'BUFR_GRID_SCREEN_KEEP - KEEP_OBS: SUBSCRIPT OUT OF RANGE', &
     &  KPT, MPTS, KTIMESLOT, MTIMESLOT
  CALL EXIT(6)
ENDIF

DO IOBS = 1, MLIMIT

  IF( YM_KEEP(KPT, KTIMESLOT, IOBS)%IINSTRUMENT == YD_NEW%IINSTRUMENT .AND. &
   &  YM_KEEP(KPT, KTIMESLOT, IOBS)%IMESSAGE    == YD_NEW%IMESSAGE    .AND. &
   &  YM_KEEP(KPT, KTIMESLOT, IOBS)%ISUBSET     == YD_NEW%ISUBSET ) THEN

    KEEP_OBS = .TRUE.
    EXIT

  ENDIF

ENDDO

END FUNCTION

!-----------------------------------------------------------------------------
! Computes a mean of observations at a grid point, adding this observation if 
! it is on the keep list. Inputs as for FIND_BEST plus PVALUES and PMEAN.
!
! This is used to provide a superobbing capability, which simply averages each
! part of the BUFR message provided in PVALUES. Missing data flags (RVIND)
! are, however, preserved. The mean will only be returned if the number of
! observations actually available is between MLIMIT and MMIN and the final 
! value has been computed. 
!
! ASSUMPTIONS: 
! 1) This routine must be called in the order the observations were
! originally stored in the keep list.
! 2) All BUFR sections are the same length (i.e. exactly the same obs type)

! Returns - TRUE if the final mean has been computed, FALSE otherwise
!         - PMEAN contains the final mean value if it has been computed 
!           and remains untouched otherwise.
!-----------------------------------------------------------------------------

FUNCTION MEAN_OBS( KPT, KTIMESLOT, YD_NEW, PVALUES, PMEAN, LNOSUPER, LSUPERLATLON, YDLOC )

USE BUFR_MOD, ONLY : RVIND, BUFR_VALID_DATA
USE MOD_GRID_SCREEN, ONLY: YLOC_INFO

INTEGER (KIND=JPIM), INTENT(IN)    :: KPT, KTIMESLOT
TYPE (YKEEP),        INTENT(IN)    :: YD_NEW
REAL (KIND=JPRD),    INTENT(IN)    :: PVALUES(:) ! Values in BUFR subset (observation)
REAL (KIND=JPRD),    INTENT(INOUT) :: PMEAN(:)   ! Meaned BUFR values 
LOGICAL,             INTENT(IN)    :: LNOSUPER(:)
LOGICAL,             INTENT(IN)    :: LSUPERLATLON
TYPE (YLOC_INFO),    INTENT(IN)    :: YDLOC

LOGICAL  :: MEAN_OBS, FOUND_OBS

INTEGER (KIND=JPIM) :: IOBS, I, NVAL, NFOUND
INTEGER (KIND=JPIM) :: IBESTOBS(1)
REAL (KIND=JPRD) :: ZCARTESIAN(3)

MEAN_OBS  = .FALSE.
FOUND_OBS = .FALSE.

IF (KPT > MPTS .OR. KPT < 1 .OR. KTIMESLOT > MTIMESLOT .OR. KTIMESLOT < 1) THEN
  WRITE(NULERR,*) 'BUFR_GRID_SCREEN_KEEP - MEAN_OBS: SUBSCRIPT OUT OF RANGE', &
     &  KPT, MPTS, KTIMESLOT, MTIMESLOT
  CALL EXIT(6)
ENDIF

! Check that sufficient observations have been found
NFOUND = COUNT(YM_KEEP(KPT, KTIMESLOT, : )%IINSTRUMENT /= -1)
IF ( NFOUND >= MMIN ) THEN

  ! Find this observation number
  DO IOBS = 1, MLIMIT
    IF( YM_KEEP(KPT, KTIMESLOT, IOBS)%IINSTRUMENT == YD_NEW%IINSTRUMENT .AND. &
     &  YM_KEEP(KPT, KTIMESLOT, IOBS)%IMESSAGE    == YD_NEW%IMESSAGE    .AND. &
     &  YM_KEEP(KPT, KTIMESLOT, IOBS)%ISUBSET     == YD_NEW%ISUBSET ) THEN
      FOUND_OBS = .TRUE.
      EXIT
    ENDIF
  ENDDO

  ! Find best observation
  IBESTOBS = MINLOC( YM_KEEP( KPT, KTIMESLOT, : )%ZDISTANCE )

  IF (FOUND_OBS) THEN

    NVAL =  SIZE(PVALUES)

    IF (YM_VALUES(KPT, KTIMESLOT) % NMEANED == 0) THEN

      ALLOCATE( YM_VALUES(KPT, KTIMESLOT) % ZP( NVAL ) )
      YM_VALUES(KPT, KTIMESLOT) % ZP(:) = PVALUES(:)
      IF(LSUPERLATLON)THEN
        ! Convert to Cartesian coordinates for averaging
        CALL LATLON2CARTESIAN(PVALUES(YDLOC%LAT),PVALUES(YDLOC%LON),&
           &                    YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN)
      ENDIF
      YM_VALUES(KPT, KTIMESLOT) % NMEANED = YM_VALUES(KPT, KTIMESLOT) % NMEANED + 1

    ELSE

      ! Keep a running total, but preserve missing data flags and take the value
      ! of the centremost observation for any "No Superob" quantities like azimuth angle 
      DO I = 1, NVAL
        IF( BUFR_VALID_DATA(REAL(YM_VALUES(KPT, KTIMESLOT) % ZP(I),JPRD)) .AND. &
          & BUFR_VALID_DATA(REAL(PVALUES(I),JPRD))) THEN
          IF( LNOSUPER(I) ) THEN
            ! Take central observation
            IF( IOBS == IBESTOBS(1) ) YM_VALUES(KPT, KTIMESLOT) % ZP(I) = PVALUES(I)
          ELSE
            ! Keep running total for meaning later
            YM_VALUES(KPT, KTIMESLOT) % ZP(I) = &
              &  YM_VALUES(KPT, KTIMESLOT) % ZP(I) + PVALUES(I)
          ENDIF
        ELSE
          YM_VALUES(KPT, KTIMESLOT) % ZP(I) = RVIND
        ENDIF
      ENDDO
      IF(LSUPERLATLON)THEN
        ! Convert to Cartesian coordinates for averaging
        CALL LATLON2CARTESIAN(PVALUES(YDLOC%LAT),PVALUES(YDLOC%LON),ZCARTESIAN)
        YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN = YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN + ZCARTESIAN
      ENDIF

      YM_VALUES(KPT, KTIMESLOT) % NMEANED = YM_VALUES(KPT, KTIMESLOT) % NMEANED + 1

    ENDIF

    IF (YM_VALUES(KPT, KTIMESLOT) % NMEANED == NFOUND) THEN

      ! Compute the mean, but preserve missing data flags and "No superob" quantitites
      DO I = 1, NVAL
        IF( BUFR_VALID_DATA(REAL(YM_VALUES(KPT, KTIMESLOT) % ZP(I),JPRD)) ) THEN
          IF( LNOSUPER(I) ) THEN
            ! Take central observation
            PMEAN(I) = YM_VALUES(KPT, KTIMESLOT) % ZP(I)
          ELSE
            ! True mean
            PMEAN(I) = YM_VALUES(KPT, KTIMESLOT) % ZP(I) &
                   & / YM_VALUES(KPT, KTIMESLOT) % NMEANED
          ENDIF
        ELSE
          PMEAN(I) = RVIND
        ENDIF
      ENDDO
      IF(LSUPERLATLON)THEN
        ! Average Cartesian coordinates
        YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN = YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN &
         &                                     / YM_VALUES(KPT, KTIMESLOT) % NMEANED
        ! Normalise
        YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN = YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN &
         & / SQRT(DOT_PRODUCT(YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN,&
         &                    YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN))
        ! Convert to latitude/longitude
        CALL CARTESIAN2LATLON(YM_VALUES(KPT, KTIMESLOT) % ZCARTESIAN,&
         &                    PMEAN(YDLOC%LAT),PMEAN(YDLOC%LON))
      ENDIF

      MEAN_OBS = .TRUE. 

      DEALLOCATE( YM_VALUES(KPT, KTIMESLOT) % ZP )

    ENDIF

  ENDIF
ENDIF

END FUNCTION

!--------------------------------------------------------------------------
! Routine to convert latitude/longitude [deg] to Cartesian coordinates
! on a normal sphere.
!--------------------------------------------------------------------------
SUBROUTINE LATLON2CARTESIAN( PLAT, PLON, PCARTESIAN )

REAL (KIND=JPRD), INTENT(IN)  :: PLAT
REAL (KIND=JPRD), INTENT(IN)  :: PLON
REAL (KIND=JPRD), INTENT(OUT) :: PCARTESIAN(3)

REAL (KIND=JPRD)  :: RADLONS, RADLATS 

! Degrees to Radians conversion 
RADLONS = PLON * DEG2RAD
RADLATS = PLAT * DEG2RAD

! Convert to Cartesian coordinates

PCARTESIAN(1) = COS(RADLONS)*COS(RADLATS)
PCARTESIAN(2) = SIN(RADLONS)*COS(RADLATS)
PCARTESIAN(3) = SIN(RADLATS)

END SUBROUTINE

!--------------------------------------------------------------------------
! Routine to convert Cartesian coordinates on a normal sphere to 
! latitude/longitude [deg] .
!--------------------------------------------------------------------------
SUBROUTINE CARTESIAN2LATLON(PCARTESIAN, PLAT, PLON)

REAL (KIND=JPRD), INTENT(IN)   :: PCARTESIAN(3)
REAL (KIND=JPRD), INTENT(OUT)  :: PLAT
REAL (KIND=JPRD), INTENT(OUT)  :: PLON

<<<<<<< HEAD
PLAT = ASIN(MIN(1.0_jprd,MAX(-1.0_JPRD,PCARTESIAN(3))))
=======
PLAT = ASIN(MIN(1.0_JPRD,MAX(-1.0_JPRD,PCARTESIAN(3))))
>>>>>>> mf-CY46T1_bf.02

IF(PCARTESIAN(3) == 1.0_JPRD)THEN
  PLON = 0.0_JPRD
ELSE
  IF (PCARTESIAN(1) == 0) THEN
    IF (PCARTESIAN(2) > 0) THEN
      PLON = PI / 2.0_JPRD
    ELSE
      PLON = -PI / 2.0_JPRD
    ENDIF
  ELSE
    PLON=ATAN2(PCARTESIAN(2),PCARTESIAN(1))
  ENDIF
ENDIF

! Radians to Degrees 
PLON = PLON / DEG2RAD
PLAT = PLAT / DEG2RAD

END SUBROUTINE

END MODULE
