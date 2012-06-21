      MODULE YOMRIP

      IMPLICIT NONE
      SAVE

!     ------------------------------------------------------------------

!*    Real time related variables (updated in UPDTIM)

!     NINDAT : run initial date in the form AAAAMMDD
!     NSSSSS : initial time in seconds (e.g. for 12h, 43200)
!     RTIMST : ABSOLUTE TIME OF THE MODEL AT START

!     NSTADD : NUMBER OF DAYS SINCE START OF THE MODEL
!     NSTASS : NUMBER OF SECONDS since start of model modulo(86400)
!     RSTATI : NUMBER OF SECONDS SINCE START OF THE MODEL
!     RTIMTR : ABSOLUTE TIME OF THE MODEL

!     RHGMT  : GMT TIME OF THE MODEL  (BETWEEN 0 AND 86400)
!     REQTIM : EQUATION OF TIME
!     RSOVR  : TRUE SOLAR TIME (GMT+EQUATION OF TIME)

!     RDEASO : DISTANCE EARTH-SUN
!     RDECLI : DECLINATION
!     RWSOVR : IN RADIANS, TRUE SOLAR TIME (GMT+EQUATION OF TIME)
!     RIP0   : I0 WEIGHTED BY THE DISTANCE EARTH-SUN

!     RCODEC : COSINE OF THE DECLINATION
!     RSIDEC :   SINE OF THE DECLINATION

!     RCOVSR : COSINE OF TRUE SOLAR TIME
!     RSIVSR :   SINE OF TRUE SOLAR TIME

!     RDTSA  : TDT  /RA
!     RDTSA2 : RDTSA**2
!     RDTS62 : RDTSA**2/6
!     RDTS22 : RDTSA**2/2

!     RTDT   : TDT


      INTEGER NINDAT 
      INTEGER NSSSSS 
      INTEGER NSTADD 
      INTEGER NSTASS 
      REAL RTIMST 
      REAL RSTATI 
      REAL RTIMTR 
      REAL RHGMT 
      REAL REQTIM 
      REAL RSOVR 
      REAL RDEASO 
      REAL RDECLI 
      REAL RWSOVR 
      REAL RIP0 
      REAL RCODEC 
      REAL RSIDEC 
      REAL RCOVSR 
      REAL RSIVSR 
      REAL RDTSA 
      REAL RDTSA2 
      REAL RDTS62 
      REAL RDTS22 
      REAL RTDT 
!     ------------------------------------------------------------------
      END MODULE YOMRIP
