      MODULE OSCAT_WIND

      IMPLICIT NONE

      INTEGER, PARAMETER :: NANT=4,NWVC=36,SPBIN=70
      INTEGER, PARAMETER :: NAMB=4,NSOLMIN=2
      REAL   , PARAMETER :: XMLE_SCALE=-0.1 ! Should be -1, but then
c                                             values are outside BUFR range
      REAL         ::BIAS(NWVC,SPBIN)

      TYPE OWIND
           INTEGER :: NSOL,ISEL,IWVC_QCFLAG
           REAL    :: WSPEED(NAMB)
           REAL    :: DSPEED(NAMB)
           REAL    :: WDIREC(NAMB)
           REAL    :: DDIREC(NAMB)
           REAL    :: XMLE  (NAMB)
      END TYPE OWIND

      INTEGER :: NWINDSTAT(NWVC,3)=0

      END

C   - ---------------------------------------------------------------

      SUBROUTINE UPDATE_WINDSTAT(KSOL,KWVC)

      USE      OSCAT_WIND
      IMPLICIT NONE

      INTEGER :: KSOL,KWVC
       
           
      IF (KSOL>=NSOLMIN) THEN
         NWINDSTAT(KWVC,2)= NWINDSTAT(KWVC,2)+1 
         NWINDSTAT(KWVC,3)= NWINDSTAT(KWVC,3)+KSOL
      ELSE
         NWINDSTAT(KWVC,1)= NWINDSTAT(KWVC,1)+1 
      ENDIF
      END

C   - ---------------------------------------------------------------

      SUBROUTINE WRITE_WINDSTAT()

      USE      OSCAT_WIND
      IMPLICIT NONE

      INTEGER :: IWVC

      WRITE(*,'(A20,36A5  )')'- Wind Inversion -',('-----',IWVC=1,NWVC)
      WRITE(*,'(A20,36I5  )')'Statistics/WVC: '  ,(IWVC,IWVC=1,NWVC)
      WRITE(*,'(A20,36I5  )')'# Empty Wind cells:',NWINDSTAT(1:NWVC,1)
      WRITE(*,'(A20,36I5  )')'# Valid Wind cells:',NWINDSTAT(1:NWVC,2)
      WRITE(*,'(A20,36F5.2)')'<# Ambiguities>:'   ,
     +        (NWINDSTAT(1:NWVC,3)+0.)/MAX(1,NWINDSTAT(1:NWVC,2))
      WRITE(*,'(A20,36A5  )')'------------------',('-----',IWVC=1,NWVC)

      END

