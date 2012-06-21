MODULE PARAM_1DVAR
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
! Declarations and Parameters for 1DVAR Suite
! -------------------------------------------

! Brett Harris (June 97)
! Rose Munro (July 97) Modified to include multiple satellite series and subtypes
! Matt Szyndel (March 2005) Added MTSAT, FY-2

      IMPLICIT NONE

!  Parameter statements

      ! Total number of satellite series and subtypes available
      ! 1=NOAA, 2=DMSP, 3=METEOSAT, 4=GOES, 5=GMS, 6=FY2, 15=MTSAT, 17=NASA
      INTEGER(KIND=JPIM), PARAMETER :: JPTSERIES  = 17
      INTEGER(KIND=JPIM), PARAMETER :: JPTSUBTYPE = 3

      ! Maximum possible number of channels
!     INTEGER_M, PARAMETER :: JPTCHAN = 47
      INTEGER(KIND=JPIM), PARAMETER :: JPTCHAN = 324

      ! Window channel selection
      INTEGER(KIND=JPIM), PARAMETER :: JPTWINCHAN(JPTSERIES,JPTSUBTYPE) = &
       RESHAPE((/ 10,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,&
                   8,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,&
                   8,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0/),(/JPTSERIES,JPTSUBTYPE/))

      ! Maximum number of satellite series used
      INTEGER(KIND=JPIM), PARAMETER :: JPTSERIES_USED = 10
      ! Maximum number of satellites used per series
      INTEGER(KIND=JPIM), PARAMETER :: JPTSATID_USED   = 10
      ! Maximum number of subtypes used per series
      INTEGER(KIND=JPIM), PARAMETER :: JPTSUBTYPE_USED = 3
      ! Maximum number of channels used per series and subtype
      INTEGER(KIND=JPIM), PARAMETER :: JPTCHAN_USED = 25

      INTEGER(KIND=JPIM), PARAMETER :: JPTTYPS = 3    ! Number of (cloud) processing types
      INTEGER(KIND=JPIM), PARAMETER :: JPTLNPF = 141  ! Length of RT model input vector
      INTEGER(KIND=JPIM), PARAMETER :: JPRTLEV = 43   ! Number of RT model levels
      INTEGER(KIND=JPIM), PARAMETER :: JPRTAV  = 4    ! Number of RT atmospheric profile variables
      INTEGER(KIND=JPIM), PARAMETER :: JPRTSAV = 5    ! Number of RT surface air variables
      INTEGER(KIND=JPIM), PARAMETER :: JPRTSSV = 1    ! Number of RT surface skin variables
      INTEGER(KIND=JPIM), PARAMETER :: JPRTCV  = 2    ! Number of RT cloud variables

      INTEGER(KIND=JPIM), PARAMETER :: JPTNLAY = 15   ! Number of mean layer Tv
      INTEGER(KIND=JPIM), PARAMETER :: JPTNPWC = 3    ! Number of PWC layers
      INTEGER(KIND=JPIM), PARAMETER :: JPRED   = 8    ! Maximum number of bias predictors+1
      INTEGER(KIND=JPIM), PARAMETER :: JBAND   = 18   ! Max number of scan bands
      INTEGER(KIND=JPIM), PARAMETER :: JPSCAN  = 60   ! Max number of scan positions
      INTEGER(KIND=JPIM), PARAMETER :: N1DIN   = 110  ! Length of 1DVAR input vector(data)
      INTEGER(KIND=JPIM), PARAMETER :: N1DOUT  = 450  ! Length of 1DVAR output vector
      INTEGER(KIND=JPIM), PARAMETER :: IOFS    = JPRTLEV*3 ! Offset to surface values

      REAL(KIND=JPRB),    PARAMETER :: Kth = 287.0597/9.806650  ! Thickness Conversion Factor
      REAL(KIND=JPRB),    PARAMETER :: Kpc = 100.0/9.806650     ! PWC Conversion Factor

END MODULE PARAM_1DVAR
