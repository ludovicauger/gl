! Declarations and Parameters for 1DVAR Suite
! -------------------------------------------

! Brett Harris (June 97)
! Rose Munro (July 97) Modified to include multiple satellite series and subtypes

      IMPLICIT NONE

!  Parameter statements

      ! Total number of satellite series and subtypes available
      ! 1=NOAA, 2=DMSP, 3=METEOSAT, 4=GOES, 5=GMS
      INTEGER, PARAMETER :: JPTSERIES  = 5
      INTEGER, PARAMETER :: JPTSUBTYPE = 3

      ! Maximum possible number of channels
      INTEGER, PARAMETER :: JPTCHAN = 47

      ! Window channel selection
      INTEGER, PARAMETER :: JPTWINCHAN(JPTSERIES,JPTSUBTYPE) = 
     &  RESHAPE((/ 10, 0, 0, 0, 0 ,
     &              8, 0, 0, 0, 0 ,
     &              8, 0, 0, 0, 0 /) ,  (/JPTSERIES,JPTSUBTYPE/))

      ! Maximum number of satellite series used
      INTEGER, PARAMETER :: JPTSERIES_USED = 4
      ! Maximum number of satellites used per series
      INTEGER, PARAMETER :: JPTSATID_USED   = 4 
      ! Maximum number of subtypes used per series
      INTEGER, PARAMETER :: JPTSUBTYPE_USED = 3
      ! Maximum number of channels used per series and subtype
      INTEGER, PARAMETER :: JPTCHAN_USED = 33

      INTEGER, PARAMETER :: JPTTYPS = 3    ! Number of (cloud) processing types
      INTEGER, PARAMETER :: JPTLNPF = 141  ! Length of RT model input vector
      INTEGER, PARAMETER :: JPRTLEV = 43   ! Number of RT model levels
      INTEGER, PARAMETER :: JPRTAV  = 4    ! Number of RT atmospheric profile variables
      INTEGER, PARAMETER :: JPRTSAV = 5    ! Number of RT surface air variables
      INTEGER, PARAMETER :: JPRTSSV = 1    ! Number of RT surface skin variables
      INTEGER, PARAMETER :: JPRTCV  = 2    ! Number of RT cloud variables

      INTEGER, PARAMETER :: JPTNLAY = 15   ! Number of mean layer Tv
      INTEGER, PARAMETER :: JPTNPWC = 3    ! Number of PWC layers
      INTEGER, PARAMETER :: JPRED   = 8    ! Maximum number of bias predictors+1
      INTEGER, PARAMETER :: JBAND   = 18   ! Max number of scan bands
      INTEGER, PARAMETER :: JPSCAN  = 30   ! Max number of scan positions
      INTEGER, PARAMETER :: N1DIN   = 130  ! Length of 1DVAR input vector(data)
      INTEGER, PARAMETER :: N1DOUT  = 450  ! Length of 1DVAR output vector
      INTEGER, PARAMETER :: IOFS    = JPRTLEV*3 ! Offset to surface values

      REAL,    PARAMETER :: Kth = 287.0597/9.806650  ! Thickness Conversion Factor
      REAL,    PARAMETER :: Kpc = 100.0/9.806650     ! PWC Conversion Factor

