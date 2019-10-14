!--------------------------------------------------------------------------

! Pre-screen BUFR satellite data for optimal coverage over assimilation 
! window and model grid. Given a set of osbervations in one or more 
! BUFR files (perhaps from different instruments) this program will 
! select only those which satisfy the conditions:

!   1) Closest to the centre of the gaussian grid point

!   2) (Optional) Within a maximum distance of the grid point centre.
!      The distance can be set to something large (e.g. 1E20) if you 
!      wish to ignore this criterion.

!   3) There are no more than a maximum number (specify 1 or more) of 
!      observations per grid point and per time slot (not necessarily 
!      the same as the model timeslot). 

!   4) (Optional) Thinned to only a subset of gaussian grid points,
!      done by taking only every Nth latitude point and Mth longitude
!      point on the gaussian grid. Set N=M=1 to keep all grid points.
!      Set M negative to cause a staggered thinning, e.g:
!
!      N = 1   M = 1       N = 2    M = 2        N = 1  M = -2
!
!        XXXXX                XOXOXO               XOXOXO
!        XXXXX                OOOOOO               OXOXOX
!        XXXXX                XOXOXO               XOXOXO

!   5) (Optional) Superobbing. All BUFR subsets matching the above
!      criteria at one grid point will be meaned together. This will
!      only be done if the specified maximum number of observations 
!      is found. The superob will be given the latitude and longitude 
!      of the grid point, and the time of the final observation used 
!      in the mean. Any missing data will be preserved, i.e. no mean
!      value will be generated for that parameter.

! The program outputs a new BUFR file corresponding to each input BUFR
! file, but containing only the screened/superobbed observations.

! 20-Jul-2007  Alan Geer and Peter Bauer  Initial version   
! 14-May-2008  Alan Geer                  Remove YOMCST dependency for pi
! 11-Jul-2008  Alan Geer                  Superobbing version
! 17-Apr-2010  R. El Khatib               dynamic allocation for bufr arrays
! 21-Oct-2010  Sean Healy                 Changes for use with GPSRO 
! 02-Feb-2015  Alan Geer                  Ability to skip unwanted lon/lat 
!                                         descriptors (required for GMI)
! 04-Jun-2014  Niels Bormann              Changes to allow data with delayed replication factors
!--------------------------------------------------------------------------

PROGRAM BUFR_GRID_SCREEN      

USE PARKIND1,              ONLY: JPIM, JPRD
USE MOD_GRID_SCREEN,       ONLY: IINSTLEN, YGEO, IOUNIT, &
     & ICOPY, ISEARCH, IYEARMOD, IMONTHMOD, IDAYMOD 
USE GAUSSGRID,             ONLY: YGRID, GETGRID, ENDGRID
USE BUFR_GRID_SCREEN_KEEP, ONLY: BEGINKEEP, ENDKEEP
USE YOMHOOK,               ONLY: LHOOK
USE BUFR_MOD

IMPLICIT NONE

CHARACTER (LEN=IINSTLEN), ALLOCATABLE :: CINST (:)

INTEGER (KIND=JPIM) :: ISDATETIME, IHOURINC, ITIMESLOT_MINS, INTIMESLOT, &
     & ILIMIT, IMIN, NINST, ITRUNC, ILONTHIN, ILATTHIN, IIDENTIFIER
INTEGER (KIND=JPIM) :: ILONLATDESCRIPTOR
INTEGER (KIND=JPIM) :: IERR, NNOSUPER, INOSUPER
LOGICAL             :: LSUPEROB
LOGICAL             :: LSUPERLATLON
REAL (KIND=JPRD)    :: ZDMINUTE, ZRADIUS
TYPE(YGEO)          :: YL_WSTART
TYPE(YGRID)         :: YL_GRID
CHARACTER(LEN=IINSTLEN), ALLOCATABLE :: CNOSUPER(:)

! Allocate Bufr arrays
CALL BUFR_ALLOC
! Make sure that Dr Hook is not active here
LHOOK = .FALSE.

! Read input parameters  
READ (IOUNIT,*) ITRUNC       ! Spectral grid truncation, e.g. 799 
READ (IOUNIT,*) ISDATETIME   ! Time window start, e.g. 2007012921
READ (IOUNIT,*) IHOURINC     ! Hours in assimilation window
READ (IOUNIT,*) ITIMESLOT_MINS ! Length of timeslot in minutes
READ (IOUNIT,*) ILIMIT       ! Maximum number of obs per grid pt/timeslot
READ (IOUNIT,*) IMIN         ! Minimum number of obs allowed (used by superob only)
READ (IOUNIT,*) ZRADIUS      ! Maximum distance from grid point
READ (IOUNIT,*) NINST        ! Number of bufr files (typically, instruments)

ALLOCATE( CINST(NINST) )
READ (IOUNIT,*) CINST (1:NINST) ! Names of bufr files

READ (IOUNIT,*) ILATTHIN     ! 1=no thinnning; N=subsample every Nth lat point
READ (IOUNIT,*) ILONTHIN     ! 1=no thinnning; M=subsample every Mth lon point

! Position of longitude/latitude in the BUFR message (1= take the first lon/lat pair; 2= take second, etc.
! Important for GMI as the first pair of lons and lats in the bufr message is the satellite position, 
! not the observation position!
READ (IOUNIT,*) ILONLATDESCRIPTOR  

READ (IOUNIT,*) LSUPEROB     ! false = off;true = superobbing
READ (IOUNIT,*) LSUPERLATLON ! false = off;true = averaging of lat/long
READ (IOUNIT,*) IIDENTIFIER  ! Satellite ID if wishing to select only one (-1 takes all)

READ (IOUNIT,*,IOSTAT=IERR) NNOSUPER ! Optionally there may be "N" followed by N bufr field names for which superobbing is wrong 
IF( IERR < 0 ) NNOSUPER = 0
ALLOCATE( CNOSUPER(NNOSUPER) )
DO INOSUPER = 1, NNOSUPER
  READ (IOUNIT,'(A)') CNOSUPER(INOSUPER)
ENDDO

! Extract components of the assimilation window start date and hour       
YL_WSTART%IYEAR  =  ISDATETIME / IYEARMOD
YL_WSTART%IMONTH = (ISDATETIME - YL_WSTART%IYEAR * IYEARMOD) / IMONTHMOD
YL_WSTART%IDAY   = (ISDATETIME - YL_WSTART%IYEAR * IYEARMOD - &
   &                  YL_WSTART%IMONTH * IMONTHMOD) / IDAYMOD
YL_WSTART%IHOUR  = (ISDATETIME - YL_WSTART%IYEAR * IYEARMOD - &
   &                  YL_WSTART%IMONTH * IMONTHMOD - YL_WSTART%IDAY * IDAYMOD)
YL_WSTART%IMINUTE = 0

! Length of assimilation time window in minutes; number of timeslots
ZDMINUTE  = IHOURINC * 60.0_JPRD      
INTIMESLOT = ANINT (ZDMINUTE / ITIMESLOT_MINS)

! Determine the parameters of the appropriate reduced Gaussian grid lats/lons   
CALL GETGRID( ITRUNC, YL_GRID, ILATTHIN, ILONTHIN)

! Set up a list of observations we want to keep
CALL BEGINKEEP( YL_GRID%INPTS, INTIMESLOT, ILIMIT, IMIN)

! Search for wanted observations
CALL SCANBUFR( ISEARCH, &
    & YL_WSTART, ITIMESLOT_MINS, INTIMESLOT, CINST, NINST, &
    & YL_GRID, ZRADIUS, LSUPEROB, LSUPERLATLON, NNOSUPER, CNOSUPER, &
    & IIDENTIFIER,ILONLATDESCRIPTOR )

! Copy (and maybe mean) observations 
CALL SCANBUFR( ICOPY,   & 
    & YL_WSTART, ITIMESLOT_MINS, INTIMESLOT, CINST, NINST, &
    & YL_GRID, ZRADIUS, LSUPEROB, LSUPERLATLON, NNOSUPER, CNOSUPER, &
    & IIDENTIFIER,ILONLATDESCRIPTOR  )

! Deallocate storage
CALL ENDGRID (YL_GRID)
CALL ENDKEEP
DEALLOCATE (CINST,CNOSUPER)

CONTAINS

!--------------------------------------------------------------------------

! Scan a set of BUFR files. Designed to be called in two different modes:

!   (1) ISEARCH  - Search BUFR files to determine the best observations 
!   (2) ICOPY    - Copy the wanted data from one BUFR file to the next

! Inputs:
!   KMODE          - mode as given above
!   YD_WSTART      - start of assimilation window,    
!   KTIMESLOT_MINS - number of minutes per timeslot
!   NTIMESLOT      - number of timeslots
!   CDINST         - array of BUFR filenames
!   KNINST         - number of BUFR filenames
!   YD_GRID        - Gaussian grid description
!   ZRADIUS        - maximum distance from grid point to keep (km)
!   LSUPEROB       - turn on superobbing (a simple mean of the BUFR values)
!   LSUPERLATLON   - when superobbing, average lat/lon
!   NNOSUPER       - number of BUFR fields that should not be averaged (instead take central point value)
!   CNOSUPER       - names of BUFR fields "
!   KID            - satellite identifier to keep exclusively (or -1 to use all)
!   KLONLATNUM     - which lon/lat field gives obs location (usually 1=1st, but maybe not)
  
!---------------------------------------------------------------------------
SUBROUTINE SCANBUFR( KMODE, &
     & YD_WSTART, KTIMESLOT_MINS, KNTIMESLOT, CDINST, KNINST, &
     & YD_GRID, ZRADIUS, LSUPEROB, LSUPERLATLON, KNOSUPER, CNOSUPER, KID, KLONLATNUM)

<<<<<<< HEAD
USE PARKIND1,         ONLY: JPIM, JPRB, JPRD
=======
USE PARKIND1,         ONLY: JPIM, JPRD
>>>>>>> mf-CY46T1_bf.02
USE MOD_GRID_SCREEN,  ONLY: BUFR_EOF, ISEARCH, ICOPY, IINSTLEN, YLOC_INFO, YGEO
USE BUFR_MOD,      ONLY: VALUES, KVALS
USE GAUSSGRID,        ONLY: YGRID, GAUSSLON, GAUSSINDEX, CLOSEST_GRIDPOINT
USE BUFR_GRID_SCREEN_KEEP, ONLY: YKEEP, STORE_BEST, KEEP_OBS, MEAN_OBS 
USE YOMLUN_IFSAUX,    ONLY: NULERR 

IMPLICIT NONE
INTEGER (KIND=JPIM), INTENT(IN)      :: KMODE, KNINST, KTIMESLOT_MINS, KNTIMESLOT, KID
REAL (KIND=JPRD), INTENT(IN)         :: ZRADIUS
CHARACTER (LEN=IINSTLEN), INTENT(IN) :: CDINST (KNINST)
TYPE(YGRID), INTENT(IN)              :: YD_GRID
TYPE(YGEO), INTENT(IN)               :: YD_WSTART
LOGICAL, INTENT(IN)                  :: LSUPEROB
LOGICAL, INTENT(IN)                  :: LSUPERLATLON
INTEGER (KIND=JPIM), INTENT(IN)      :: KNOSUPER
CHARACTER(LEN=IINSTLEN), INTENT(IN)  :: CNOSUPER(KNOSUPER)
INTEGER (KIND=JPIM), INTENT(IN)      :: KLONLATNUM

INTEGER (KIND=JPIM) :: IINST, IK, IRET, I_MESSAGE, I_USEDLEN, I_IN, I_OUT
INTEGER (KIND=JPIM) :: NOBS, IEL, ITIMESLOT, IGRIB_LAT, IGRIB_LON
INTEGER (KIND=JPIM) :: IKEPT, ITOTAL, I_SUBSET, IGGRID
INTEGER (KIND=JPIM) :: IRPTR, IWPTR
INTEGER (KIND=JPIM) :: IIDLOC, IID
INTEGER (KIND=JPIM) :: INOSUPER, ILOC
LOGICAL, ALLOCATABLE :: LNOSUPER(:)

REAL (KIND=JPRD)    :: ZLON, ZDTOR, ZPI 
LOGICAL             :: LDONE

REAL (KIND=JPRD) :: ZVALUES (KVALS)         
<<<<<<< HEAD
!!REAL (KIND=JPRB), POINTER :: ZPVALUES (:)         
=======
REAL (KIND=JPRD), POINTER :: ZPVALUES (:)         
>>>>>>> mf-CY46T1_bf.02

TYPE (YLOC_INFO) :: YLLOC
TYPE (YGEO)      :: YLGEO_OBS
TYPE (YGEO)      :: YLGEO_SOBS
TYPE (YKEEP)     :: YL_NEW

! Functions called
#include "distance_between.h"

ZPI   = 2.0_JPRD*ASIN(1.0_JPRD)
ZDTOR = ZPI/180.0_JPRD  ! degrees to radians   

! Loop over instruments
DO IINST = 1, KNINST

  ! Open file containing original BUFR data, and if copying, an output file too
  IRET = 0 
  CALL PBOPEN (IRPTR, TRIM(CDINST (IINST)), 'R',IRET)
  IF ( KMODE == ICOPY .AND. IRET >= 0) THEN
    CALL PBOPEN (IWPTR, TRIM(CDINST (IINST)) // '.thinned','W',IRET)
    
    
  ENDIF
  IF(IRET == -1) STOP 'OPEN FAILED'
  IF(IRET == -2) STOP 'Invalid file name'
  IF(IRET == -3) STOP 'Invalid open mode specified'

  I_MESSAGE = 0
  IRET      = 0
  ITOTAL    = 0
  IKEPT     = 0

  DO WHILE (IRET /= BUFR_EOF) 

    I_MESSAGE = I_MESSAGE + 1

    ! Read one BUFR message
    CALL READ_MESSAGE(IRPTR, NOBS, IEL, I_USEDLEN, IRET)
    IF (IRET == BUFR_EOF) EXIT
    IF (IRET /= 0) THEN
      IF (KMODE == ISEARCH) WRITE (NULERR,'(A,I0,A)') 'BUFR message ', &
            &                 I_MESSAGE, ' corrupted. Skipping it.'
      CYCLE
    ENDIF
    
    ITOTAL = ITOTAL + NOBS

     ! Find lon, lat and time array positions within the expanded BUFR data
    CALL FIND_LOCATION(YLLOC,KLONLATNUM)
    
    ! Find satellite ID location in BUFR data
    IIDLOC = FIND_DESCRIPTOR ('SATELLITE IDENTIFIER',1)

    ! Find locations of BUFR fields that should not be superobbed, but use central pt. info instead
    ALLOCATE( LNOSUPER(I_USEDLEN) )
    LNOSUPER=.FALSE.
    DO INOSUPER = 1, KNOSUPER
      CALL FIND_DESCRIPTORS(CNOSUPER(INOSUPER),LNOSUPER)
    ENDDO

    I_SUBSET = 0
    DO IK = 1, NOBS

      I_IN  = (IK-1)*IEL + 1
      I_OUT = I_SUBSET*I_USEDLEN + 1  

      ! Find lon (0-360), lat and time of the observation
      CALL GEOLOCATION_GET(YLLOC, VALUES( I_IN : I_IN+I_USEDLEN-1 ), YLGEO_OBS)

      ! Find satellite ID
      IID = VALUES(I_IN + IIDLOC - 1)

      IF (KID >= 0 .AND. IID /= KID) THEN
        ! Ignore satellites except the one identified by KID (e.g., SSM/I F-13 = 246)
        CYCLE
      ENDIF

      ! Identify the closest grid point
      CALL CLOSEST_GRIDPOINT( YD_GRID, YLGEO_OBS%ZLAT, YLGEO_OBS%ZLON, &
                  &      IGRIB_LAT, IGRIB_LON)
      IGGRID = GAUSSINDEX( YD_GRID, IGRIB_LAT, IGRIB_LON)

      ! Bin to a particular timeslot
      CALL BIN_TIME( YLGEO_OBS, YD_WSTART, KTIMESLOT_MINS, ITIMESLOT) 

      IF (ITIMESLOT < 1 .OR. ITIMESLOT > KNTIMESLOT) THEN
        ! Ignore data outside the time window
        CYCLE
      ENDIF

      YL_NEW%IINSTRUMENT = IINST
      YL_NEW%IMESSAGE    = I_MESSAGE
      YL_NEW%ISUBSET     = IK
      YL_NEW%ZDISTANCE   = 1E20

      IF (KMODE == ISEARCH) THEN          

        ! Find distance (in m) from centre of grid point
        ZLON = GAUSSLON( YD_GRID, IGRIB_LAT, IGRIB_LON)
        YL_NEW%ZDISTANCE = DISTANCE_BETWEEN( ZDTOR*YLGEO_OBS%ZLAT, &
                & ZDTOR*YLGEO_OBS%ZLON, ZDTOR*YD_GRID%ZLAT(IGRIB_LAT), ZDTOR*ZLON) 

        IF (YL_NEW%ZDISTANCE > ZRADIUS*1E3) THEN
          ! Ignore data too far away from the grid point centre
          CYCLE
        ENDIF

        ! Update the keep list if this is a better observation than before
        CALL STORE_BEST( IGGRID, ITIMESLOT, YL_NEW)

      ELSE ! (KMODE == ICOPY) 
        IF (LSUPEROB) THEN

          ! Add this message to the running mean if it's on the list of best observations
          IF (MEAN_OBS( IGGRID, ITIMESLOT, YL_NEW, VALUES (I_IN : I_IN+I_USEDLEN-1), &
           &   ZVALUES (I_OUT : I_OUT+I_USEDLEN-1), LNOSUPER, LSUPERLATLON, YLLOC )) THEN

            ! Final mean is available to write to file

            CALL GEOLOCATION_GET(YLLOC, VALUES (I_IN : I_IN+I_USEDLEN-1), YLGEO_OBS)
            IF(LSUPERLATLON)THEN
              ! Use averaged lat/lon and use time of this obs
              CALL GEOLOCATION_GET(YLLOC, ZVALUES (I_OUT : I_OUT+I_USEDLEN-1), YLGEO_SOBS)
              YLGEO_OBS%ZLAT = YLGEO_SOBS%ZLAT
              YLGEO_OBS%ZLON = YLGEO_SOBS%ZLON
            ELSE
            ! Impose this grid point's latitude and longitude and use time of this obs
            YLGEO_OBS%ZLAT = YD_GRID%ZLAT(IGRIB_LAT)
            YLGEO_OBS%ZLON = GAUSSLON( YD_GRID, IGRIB_LAT, IGRIB_LON)
            ENDIF
            CALL GEOLOCATION_SET(YLLOC, ZVALUES (I_OUT : I_OUT+I_USEDLEN-1), YLGEO_OBS)

            I_SUBSET = I_SUBSET + 1  
          ENDIF

        ELSE

          ! See if it's on the list of best observations
          IF ( KEEP_OBS( IGGRID, ITIMESLOT, YL_NEW) ) THEN

            ! Copy this observation into the output message. Testing showed 
            ! that the copying of the full VALUES array is by far the slowest 
            ! part of this code. For speed we copy only the part actually 
            ! containing data elements from the full array section. 
            ZVALUES (I_OUT : I_OUT+I_USEDLEN-1) = VALUES (I_IN : I_IN+I_USEDLEN-1) 
            I_SUBSET = I_SUBSET + 1                    

          ENDIF 

        ENDIF 
      ENDIF
    ENDDO

    IF ( KMODE == ICOPY  .AND. I_SUBSET > 0) THEN

      CALL WRITE_MESSAGE (IWPTR, IEL, I_SUBSET, I_USEDLEN, &
        &       ZVALUES(1:I_SUBSET*I_USEDLEN) )

      IKEPT = IKEPT + I_SUBSET

    ENDIF

    DEALLOCATE(LNOSUPER)

  ENDDO

  CALL PBCLOSE (IRPTR, IRET)
  IF (KMODE == ICOPY) THEN

    CALL PBCLOSE (IWPTR, IRET)

    WRITE (*,'(A,I0,A,I0,A,A)') 'Grid pre-screening: Retained ', IKEPT, &
      & ' observations from ', ITOTAL,' in file ', TRIM( CDINST (IINST) )

  ENDIF

ENDDO

END SUBROUTINE

!-------------------------------------------------------------------------------
!
! Read one message from a BUFR file
!
! Inputs:
!
!   IRPTR  - file pointer for reading from PBOPEN (note NOT a fortran LUN)
!
! Outputs:
!
!   IRET   - return code from BUFR subroutines. 0 = success; 
!            not zero = failure; -1 = end of file (EOF)
!   NOBS   - number of observations (subsets) in BUFR file
!   IEL    - length of section of VALUES array devoted to each subset
!   K_USEDLEN - the part of IEL actually used (the rest will be lots of zeroes)
!
! Globals affected:
!
!   The principal effect of this routine is on the BUFR_MODULE globals. This 
!   is where the extracted data is placed.
!   
!-------------------------------------------------------------------------------

SUBROUTINE READ_MESSAGE(IRPTR, NOBS, IEL, K_USEDLEN, IRET)

USE PARKIND1, ONLY: JPIM
USE BUFR_MOD, ONLY: KVALS, KBUFF, JBYTE, KBUFL, KSUP, KSEC0, KSEC1, KSEC2, &
     & KSEC3, KSEC4, CNAMES, CUNITS, VALUES, CVALS, KTDLEN, KTDLST, KTDEXL, &
     & KTDEXP, JWORK, KELEM
USE MOD_GRID_SCREEN, ONLY: BUFR_EOF, KDLEN
USE YOMLUN_IFSAUX,   ONLY: NULERR 

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN)  :: IRPTR
INTEGER (KIND=JPIM), INTENT(OUT) :: IRET, NOBS, IEL, K_USEDLEN

INTEGER (KIND=JPIM) :: I, IWLEN

! Read message from file
KBUFL = 0
CALL PBBUFR (IRPTR, KBUFF, JBYTE, KBUFL, IRET) 
IF (IRET == BUFR_EOF) THEN 
  ! End of file reached
  RETURN
ELSE IF (IRET /= 0) THEN
  WRITE (NULERR,'(A,I0)') 'Error in reading from bufr file (PBREAD): ', IRET
  RETURN
ENDIF

! Extract first two sections of bufr message
IRET = 0
CALL BUS012 (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, IRET)
IF (IRET /= 0) THEN
  WRITE (NULERR,'(A,I0)') 'Error decoding bufr message (BUS012): ', IRET
  RETURN
ENDIF

NOBS = KSUP (6)
IF (NOBS > 1) THEN
  IEL = JWORK / NOBS
ELSE 
  IEL = KELEM
ENDIF

! Extract whole bufr message
CALL BUFREX (KBUFL, KBUFF, KSUP, KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
          & IEL, CNAMES, CUNITS, KVALS, VALUES, CVALS, IRET)
	  
IF (IRET /= 0) THEN
  WRITE(NULERR,'(A,I0)') 'Error extracting bufr message (BUFREX): ',IRET
  RETURN
ENDIF

CALL BUSEL (KTDLEN, KTDLST, KTDEXL, KTDEXP, IRET)

IF (IRET /= 0) THEN
  WRITE(NULERR,'(A,I0)') 'Error extracting bufr message (BUSEL): ',IRET
  RETURN
ENDIF

K_USEDLEN = KTDEXL    ! Actual number of data elements per observation

! Modifications for data with delayed replication factors
IWLEN=0
DO I=1,KTDEXL
  IF(KTDEXP(I) == 031001 .OR. KTDEXP(I) == 031002) THEN
    IWLEN=IWLEN+1
    KDATA(IWLEN)=NINT(VALUES(I))
  ENDIF
ENDDO
IF(IWLEN == 0)THEN
  KDLEN=3
  KDATA(1:KDLEN)=0
ELSE
  KDLEN=IWLEN
ENDIF

END SUBROUTINE

!--------------------------------------------------------------------------------

! Write one message to a BUFR file

! Inputs:

!   IWPTR - file pointer for writing from PBOPEN

! Outputs:

!   KNOBS     - number of observations (subsets) to put in BUFR file
!   K_USEDLEN - length of PVALUES array devoted to each subset
!   PVALUES   - array of data values to be placed in BUFR file

! Globals:

!   The principal input for this routine comes from the BUFR_MODULE globals. 
!   These should have already been filled, probably via a call to READ_MESSAGE
  
!--------------------------------------------------------------------------------

SUBROUTINE WRITE_MESSAGE(IWPTR, KEL, KNOBS, K_USEDLEN, PVALUES)

<<<<<<< HEAD
USE PARKIND1,        ONLY: JPIM, JPRB, JPRD
=======
USE PARKIND1,        ONLY: JPIM, JPRD
>>>>>>> mf-CY46T1_bf.02
USE MOD_GRID_SCREEN, ONLY: KDLEN,KDLEN_GPSRO,KGPSRO_BSTYPE,KGPSRO_NUM
USE BUFR_MOD,     ONLY: KVALS, KBUFL, KSEC0, KSEC1, KSEC2, KSEC3, &
     &   KSEC4, CVALS, KTDLEN, KTDLST, KDATA, KBUFR, KTDEXP
USE YOMLUN_IFSAUX,   ONLY: NULERR 

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT(IN) :: IWPTR, KEL, KNOBS, K_USEDLEN
REAL    (KIND=JPRD), INTENT(IN) :: PVALUES( KNOBS*K_USEDLEN )

INTEGER (KIND=JPIM) :: IERR,IDLEN
INTEGER (KIND=JPIM) :: i,j

KSEC3 (3) = KNOBS

IDLEN = KDLEN ! default value

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! if a GPSRO observation use different IDLEN and KDATA array 
! Check the BUFR subtype
!

! This special treatment may well not be necessary anymore
! after the modifications in READ_MESSAGE for delayed replication
! factors (NB).

IF (KSEC1(7) == KGPSRO_BSTYPE) THEN

! defines the used elements of the KDATA array

   IDLEN = KDLEN_GPSRO
!
! fills in the appropriate elements of KDATA for GPSRO
!  
   KDATA(1)=NINT(PVALUES(KGPSRO_NUM))

   j=1
   DO i=1,NINT(PVALUES(KGPSRO_NUM))
      j=j+1
      KDATA(j)=1
   ENDDO
   j=j+1
   KDATA(j)=NINT(PVALUES(KGPSRO_NUM))*7+KGPSRO_NUM
   j=j+1
   KDATA(j)=NINT(PVALUES(KGPSRO_NUM))
   j=j+1
   KDATA(j)=NINT(PVALUES(KGPSRO_NUM))
ENDIF

CALL BUFREN  (KSEC0, KSEC1, KSEC2, KSEC3, KSEC4,&
          &  KTDLEN, KTDLST, IDLEN, KDATA, K_USEDLEN,&
          &  KVALS, PVALUES, CVALS, KBUFL, KBUFR, IERR) 
IF (IERR /= 0) THEN
  WRITE(NULERR,'(A,I0)') 'BUFR_PRESCREEN: Encoding BUFR failed in BUFREN code: ',IERR
  CALL EXIT (1)
ENDIF

CALL PBWRITE (IWPTR, KBUFR, KBUFL*4, IERR) 
IF (IERR /= KBUFL*4) THEN
  WRITE(NULERR,'(A,I0)') 'BUFR_PRESCREEN: Writing BUFR failed in PBWRITE code: ',IERR
  CALL EXIT (2)
ENDIF

END SUBROUTINE

!--------------------------------------------------------------------------------
! Find the timeslot index of this observation 

! Inputs:
!   YDGEO      - geolocation (including time) of osbervation
!   YD_WSTART  - start time of time window
!   KTIMESLOT_MINUTES - length of timeslot in minutes

! Outputs:
!   KTIMESLOT  - timeslot index

!--------------------------------------------------------------------------------

SUBROUTINE BIN_TIME( YDGEO, YD_WSTART, KTIMESLOT_MINS, KTIMESLOT)

USE PARKIND1,        ONLY: JPIM, JPRD
USE MOD_GRID_SCREEN, ONLY: YGEO
USE YOMLUN_IFSAUX,   ONLY: NULERR 

IMPLICIT NONE

TYPE(YGEO),          INTENT(IN)  :: YDGEO, YD_WSTART
INTEGER (KIND=JPIM), INTENT(IN)  :: KTIMESLOT_MINS
INTEGER (KIND=JPIM), INTENT(OUT) :: KTIMESLOT

INTEGER (KIND=JPIM) :: IERR, IDAYDIFF, IMINDIFF

! Find time difference (in days) between obs and start of assimilation window
CALL DAYDIFF(YDGEO%IYEAR, YDGEO%IMONTH, YDGEO%IDAY, YD_WSTART%IYEAR, &
  &               YD_WSTART%IMONTH, YD_WSTART%IDAY, IDAYDIFF, IERR)
IF (IERR /= 0) THEN
  WRITE(NULERR,'(A,I0)') 'BUFR_PRESCREEN: Bad observation or assimilation time;'// &
     &  'in DAYDIFF code: ',IERR
  CALL EXIT (3)
ENDIF

! Find time difference in minutes
IMINDIFF = IDAYDIFF*24*60 + (YDGEO%IHOUR - YD_WSTART%IHOUR)*60 + &
     &       (YDGEO%IMINUTE - YD_WSTART%IMINUTE)

! Locate timeslot (on a binning principle, not a nearest time)
KTIMESLOT = 1 + (IMINDIFF / KTIMESLOT_MINS)

END SUBROUTINE

!--------------------------------------------------------------------------------

! Extract from within the expanded BUFR output the geolocation information

! Input:
!   YDLOC   - the array locations of the information
!   PSUBSET - part of the expanded array of BUFR output starting at the beginning 
!             of the observation

! Output: 
!   YDGEO   - structure containing the geolocation
  
!--------------------------------------------------------------------------------

SUBROUTINE GEOLOCATION_GET(YDLOC, PSUBSET,YDGEO)

<<<<<<< HEAD
USE PARKIND1,        ONLY: JPIM, JPRB, JPRD
=======
USE PARKIND1,        ONLY: JPIM, JPRD
>>>>>>> mf-CY46T1_bf.02
USE MOD_GRID_SCREEN, ONLY: YLOC_INFO, YGEO

IMPLICIT NONE

TYPE(YLOC_INFO),    INTENT(IN)  :: YDLOC
REAL(KIND=JPRD),    INTENT(IN)  :: PSUBSET(:)        
TYPE(YGEO),         INTENT(OUT) :: YDGEO

! Determine latitude (-90 to 90), longitude (forced to 0-360), time of obs
YDGEO%ZLAT    = PSUBSET (YDLOC%LAT)
YDGEO%ZLON    = MOD( PSUBSET (YDLOC%LON) + 360.0_JPRD, 360.0_JPRD)
YDGEO%IYEAR   = PSUBSET (YDLOC%YR)
YDGEO%IMONTH  = PSUBSET (YDLOC%MON)
YDGEO%IDAY    = PSUBSET (YDLOC%DAY)
YDGEO%IHOUR   = PSUBSET (YDLOC%HR)
YDGEO%IMINUTE = PSUBSET (YDLOC%MIN)
YDGEO%ISECOND = PSUBSET (YDLOC%SEC)

END SUBROUTINE GEOLOCATION_GET

!--------------------------------------------------------------------------------

! Set the geolocation information within the expanded BUFR message 

! Input:
!   YDLOC   - the array locations of the information
!   YDGEO   - structure containing the geolocation
! Modified:
!   PSUBSET - part of the expanded array of BUFR output starting at the beginning 
!             of the observation
  
!--------------------------------------------------------------------------------

SUBROUTINE GEOLOCATION_SET(YDLOC, PSUBSET, YDGEO)

<<<<<<< HEAD
USE PARKIND1,        ONLY: JPIM, JPRB, JPRD
=======
USE PARKIND1,        ONLY: JPIM, JPRD
>>>>>>> mf-CY46T1_bf.02
USE MOD_GRID_SCREEN, ONLY: YLOC_INFO, YGEO

IMPLICIT NONE

TYPE(YLOC_INFO),    INTENT(IN)    :: YDLOC
REAL(KIND=JPRD),    INTENT(INOUT) :: PSUBSET(:)        
TYPE(YGEO),         INTENT(IN)    :: YDGEO

! Set latitude (-90 to 90), longitude (forced to -180 to +180), time of obs
PSUBSET (YDLOC%LAT) = YDGEO%ZLAT    
PSUBSET (YDLOC%LON) = MOD( YDGEO%ZLON + 180.0_JPRD, 360.0_JPRD) - 180.0_JPRD
PSUBSET (YDLOC%YR)  = YDGEO%IYEAR   
PSUBSET (YDLOC%MON) = YDGEO%IMONTH  
PSUBSET (YDLOC%DAY) = YDGEO%IDAY    
PSUBSET (YDLOC%HR)  = YDGEO%IHOUR   
PSUBSET (YDLOC%MIN) = YDGEO%IMINUTE 
PSUBSET (YDLOC%SEC) = YDGEO%ISECOND 

END SUBROUTINE GEOLOCATION_SET

!---------------------------------------------------------------------------

! Find within the BUFR data descriptors the locations of the time and 
! location info

! Input:
!   KLONLATNUM - if multiple lon/lat descriptors, which to use?

! Output: 
!   YDLOC  - structure containing the locations
  
!----------------------------------------------------------------------------

SUBROUTINE FIND_LOCATION( YDLOC, KLONLATNUM)

USE PARKIND1,        ONLY: JPIM
USE MOD_GRID_SCREEN, ONLY: YLOC_INFO

IMPLICIT NONE

INTEGER, INTENT(IN) :: KLONLATNUM
TYPE(YLOC_INFO),  INTENT(OUT) :: YDLOC

! Determine locations of lon, lat and time info 
YDLOC%LAT = FIND_DESCRIPTOR ('LATITUDE',KLONLATNUM)
YDLOC%LON = FIND_DESCRIPTOR ('LONGITUDE',KLONLATNUM)
YDLOC%YR  = FIND_DESCRIPTOR ('YEAR',1)
YDLOC%MON = FIND_DESCRIPTOR ('MONTH',1)
YDLOC%DAY = FIND_DESCRIPTOR ('DAY',1)
YDLOC%HR  = FIND_DESCRIPTOR ('HOUR',1)
YDLOC%MIN = FIND_DESCRIPTOR ('MINUTE',1)
YDLOC%SEC = FIND_DESCRIPTOR ('SECOND',1)

END SUBROUTINE FIND_LOCATION

!-----------------------------------------------------------------------------

! Find within the BUFR data descriptors the location of the Nth match
! and ignoring any trailing characters, e.g. searching for 'LONGITUDE'
! will be allowed to match 'LONGITUDE (COARSE ACCURACY)'
! Usually you want the first match (i.e. N=1) but not for e.g. GMI lon/lat

! Input: 
!   CFIND  - name of descriptor to find, e.g. 'YEAR'
!   KN     - take the Nth descriptor matching this name (set to 1 if in doubt)

! Return value:
!          - array location of this descriptor or zero if not found

! Globals:
!   CNAMES - array of BUFR data descriptors (as returned by BUFREX)
!   KELEM  - its dimensions
  
!-----------------------------------------------------------------------------

FUNCTION FIND_DESCRIPTOR (CFIND, KN)

USE PARKIND1,    ONLY: JPIM, JPRD
USE BUFR_MOD, ONLY: KELEM, CNAMES

IMPLICIT NONE

CHARACTER (LEN=*), INTENT (IN) :: CFIND 
INTEGER, INTENT(IN) :: KN

INTEGER   (KIND=JPIM) :: FIND_DESCRIPTOR
INTEGER   (KIND=JPIM) :: IELEM, ISIZE_FIND, INFIND

FIND_DESCRIPTOR = 0
ISIZE_FIND = LEN_TRIM(CFIND)
IELEM = 1
INFIND = KN

! Search array of data descriptors
DO WHILE (IELEM <= KELEM) 

  IF (ICHAR(CNAMES(IELEM)(1:1)) == 0) THEN
    ! We have reached the end of any descriptors
    EXIT
  ENDIF

  IF (CNAMES(IELEM)(1:ISIZE_FIND) == TRIM(CFIND)) THEN
    IF (INFIND <= 1) THEN
      ! Descriptor found
      FIND_DESCRIPTOR = IELEM
      EXIT
    ELSE
      ! Skip this one and look for another
      INFIND = INFIND-1
    ENDIF
  ENDIF    

  IELEM = IELEM + 1

ENDDO

END FUNCTION 

!-----------------------------------------------------------------------------
! Find within the BUFR data descriptors the location all matches
! and ignoring any trailing characters, e.g. searching for 'LONGITUDE'
! will be allowed to match 'LONGITUDE (COARSE ACCURACY)'

! Input: 
!   CFIND  - name of descriptor to find, e.g. 'YEAR'
! Return value:
!          - logical array giving the position of the matches

! Globals:
!   CNAMES - array of BUFR data descriptors (as returned by BUFREX)
!   KELEM  - its dimensions
  
!-----------------------------------------------------------------------------

SUBROUTINE FIND_DESCRIPTORS (CFIND, LELEM)

USE PARKIND1,    ONLY: JPIM, JPRD
USE BUFR_MOD, ONLY: KELEM, CNAMES
USE YOMLUN_IFSAUX,    ONLY: NULERR

IMPLICIT NONE

CHARACTER (LEN=*), INTENT (IN)       :: CFIND 
LOGICAL, INTENT(INOUT), DIMENSION(:) :: LELEM

INTEGER   (KIND=JPIM) :: IELEM, ISIZE_FIND

ISIZE_FIND = LEN_TRIM(CFIND)
IELEM = 1

! Search array of data descriptors
DO WHILE (IELEM <= KELEM) 

  IF (ICHAR(CNAMES(IELEM)(1:1)) == 0) THEN
    ! We have reached the end of any descriptors
    EXIT
  ENDIF

  IF (CNAMES(IELEM)(1:ISIZE_FIND) == TRIM(CFIND)) THEN
    ! Descriptor found
    IF(IELEM <= SIZE(LELEM))THEN
      LELEM(IELEM) = .TRUE.
    ELSE
      WRITE(NULERR,'(A,I5,I5)') 'FIND_DESCRIPTORS: LENGTH OF LELEM IS INSUFFICIENT',IELEM, SIZE(LELEM)
      CALL EXIT (1)
    ENDIF
  ENDIF    

  IELEM = IELEM + 1

ENDDO

END SUBROUTINE

END PROGRAM
