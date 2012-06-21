MODULE PARAM_1DVAR
#include "tsmbkind.h" 
! Declarations and Parameters for 1DVAR Suite
! -------------------------------------------

! Brett Harris (June 97)
! Rose Munro (July 97) Modified to include multiple satellite series and subtypes

      IMPLICIT NONE

!  Parameter statements

      ! Total number of satellite series and subtypes available
      ! 1=NOAA, 2=DMSP, 3=METEOSAT, 4=GOES, 5=GMS, 6=NASA
      INTEGER_M, PARAMETER :: JPTSERIES  = 6
      INTEGER_M, PARAMETER :: JPTSUBTYPE = 3

      ! Maximum possible number of channels
!     INTEGER_M, PARAMETER :: JPTCHAN = 47
      INTEGER_M, PARAMETER :: JPTCHAN = 324

      ! Window channel selection
      INTEGER_M, PARAMETER :: JPTWINCHAN(JPTSERIES,JPTSUBTYPE) = &
       RESHAPE((/ 10, 0, 0, 0, 0, 0 ,&
                   8, 0, 0, 0, 0, 0 ,&
                   8, 0, 0, 0, 0, 0 /) ,  (/JPTSERIES,JPTSUBTYPE/))

      ! Maximum number of satellite series used
      INTEGER_M, PARAMETER :: JPTSERIES_USED = 6
      ! Maximum number of satellites used per series
      INTEGER_M, PARAMETER :: JPTSATID_USED   = 10
      ! Maximum number of subtypes used per series
      INTEGER_M, PARAMETER :: JPTSUBTYPE_USED = 3
      ! Maximum number of channels used per series and subtype
      INTEGER_M, PARAMETER :: JPTCHAN_USED = 25

      INTEGER_M, PARAMETER :: JPTTYPS = 3    ! Number of (cloud) processing types
      INTEGER_M, PARAMETER :: JPTLNPF = 141  ! Length of RT model input vector
      INTEGER_M, PARAMETER :: JPRTLEV = 43   ! Number of RT model levels
      INTEGER_M, PARAMETER :: JPRTAV  = 4    ! Number of RT atmospheric profile variables
      INTEGER_M, PARAMETER :: JPRTSAV = 5    ! Number of RT surface air variables
      INTEGER_M, PARAMETER :: JPRTSSV = 1    ! Number of RT surface skin variables
      INTEGER_M, PARAMETER :: JPRTCV  = 2    ! Number of RT cloud variables

      INTEGER_M, PARAMETER :: JPTNLAY = 15   ! Number of mean layer Tv
      INTEGER_M, PARAMETER :: JPTNPWC = 3    ! Number of PWC layers
      INTEGER_M, PARAMETER :: JPRED   = 8    ! Maximum number of bias predictors+1
      INTEGER_M, PARAMETER :: JBAND   = 18   ! Max number of scan bands
      INTEGER_M, PARAMETER :: JPSCAN  = 30   ! Max number of scan positions
      INTEGER_M, PARAMETER :: N1DIN   = 110  ! Length of 1DVAR input vector(data)
      INTEGER_M, PARAMETER :: N1DOUT  = 450  ! Length of 1DVAR output vector
      INTEGER_M, PARAMETER :: IOFS    = JPRTLEV*3 ! Offset to surface values

      REAL_B,    PARAMETER :: Kth = 287.0597/9.806650  ! Thickness Conversion Factor
      REAL_B,    PARAMETER :: Kpc = 100.0/9.806650     ! PWC Conversion Factor

END MODULE PARAM_1DVAR
