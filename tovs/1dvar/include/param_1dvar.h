! Declarations and Parameters for 1DVAR Suite
! -------------------------------------------

! Brett Harris (June 97)
! Rose Munro (July 97) Modified to include multiple satellite series and subtypes

      IMPLICIT NONE

!  Parameter statements

      ! Total number of satellite series available
      ! 1=NOAA, 2=DMSP, 3=METEOSAT, 4=GOES, 5=GMS
      INTEGER, PARAMETER :: JPTSERIES = 5

      ! Maximum possible number of channels
      INTEGER, PARAMETER :: JPTCHAN = 27

      ! Window channel selection
      INTEGER, PARAMETER :: JPTWINCHAN(JPTSERIES) = (/ 8, 0, 0, 0, 0 /)

      ! Maximum number of satellite series used
      INTEGER, PARAMETER :: JPTSERIES_USED = 4
      ! Maximum number of satellites used per series
      INTEGER, PARAMETER :: JPTSATID_USED   = 4 
      ! Maximum number of subtypes used per series
      INTEGER, PARAMETER :: JPTSUBTYPE_USED = 3
      ! Maximum number of channels used per series and subtype
      INTEGER, PARAMETER :: JPTCHAN_USED = 25

      INTEGER, PARAMETER :: JPTTYPS = 3    ! Number of (cloud) processing types
      INTEGER, PARAMETER :: JPRTLEV = 40   ! Number of RT model levels
      INTEGER, PARAMETER :: JPHUMLV = 15   ! Number of moisture levels
      INTEGER, PARAMETER :: JPTLNPF = 67   ! Length of RT model input vector
      INTEGER, PARAMETER :: JPTNLAY = 15   ! Number of mean layer Tv
      INTEGER, PARAMETER :: JPTNPWC = 3    ! Number of PWC layers
      INTEGER, PARAMETER :: JPRED   = 8    ! Maximum number of bias predictors+1
      INTEGER, PARAMETER :: JBAND   = 18   ! Max number of scan bands
      INTEGER, PARAMETER :: N1DIN   = 110  ! Length of 1DVAR input vector(data)
      INTEGER, PARAMETER :: N1DOUT  = 250  ! Length of 1DVAR output vector
      INTEGER, PARAMETER :: IOFS    = JPRTLEV+JPHUMLV ! Offset to surface values

      REAL,    PARAMETER :: Kth = 287.0597/9.806650  ! Thickness Conversion Factor
      REAL,    PARAMETER :: Kpc = 100.0/9.806650     ! PWC Conversion Factor

