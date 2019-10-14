      MODULE KSCAT_WIND

      IMPLICIT NONE

      INTEGER, PARAMETER :: NANT=4,SPBIN=70
      INTEGER, PARAMETER :: NAMB=4,NSOLMIN=2

c     set the maxwvc as the highest number of wvc to initialize tha XDAT matrix  
      INTEGER, PARAMETER :: MXWVC=38,NOWVC=36,NRWVC=21,NHWVC=38,NSWVC=38

      REAL   , PARAMETER :: XMLE_SCALE=-0.1 ! Should be -1, but then
c                                             values are outside BUFR range

      TYPE OWIND
           INTEGER :: NSOL,ISEL,IWVC_QCFLAG
           REAL    :: WSPEED(NAMB)
           REAL    :: DSPEED(NAMB)
           REAL    :: WDIREC(NAMB)
           REAL    :: DDIREC(NAMB)
           REAL    :: XMLE  (NAMB)
      END TYPE OWIND

      INTEGER :: NWINDSTAT(MXWVC,3)=0

      END

