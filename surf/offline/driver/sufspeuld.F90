      SUBROUTINE SUFSPEULD


      USE YOMFORC1S  , ONLY : JPSTPFC  ,UFI      ,VFI      ,TFI      ,&
     &            QFI      ,PSFI     ,SRFFI    ,TRFFI    ,R30FI    ,&
     &            S30FI    ,R30FI_C  ,S30FI_C  ,DTIMFC   ,RTSTFC   ,&
     &            NSTPFC
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS   ,RTIMST
      USE YOMCT01S , ONLY : NSTOP
      USE YOMCST   , ONLY : RTT      ,RDAY
      USE YOMLUN1S , ONLY : NULOUT   ,NULFOR
      USE YOMDYN1S , ONLY : TSTEP
      USE YOMLOG1S , ONLY : LDBGS1
      USE YOMGF1S  , ONLY : RALT
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
#ifdef DOC

!**** *SUFSPEULD  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                   FOR THE GARDEREN SPEULDERBOS SITE

!     PURPOSE.
!     --------
!        Initialize the common block YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFSPEULD*

!     EXPLICIT ARGUMENTS :  
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMFORC
!        COMMON  YOMRIP
!        COMMON  YOMLUN1S
!        COMMON  YOMDYN1S
!        COMMON  YOMGC1S
!        COMMON  YOMLOG1S

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------
!        IYMD2C

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-FRANCOIS MAHFOUF AND PEDRO VITERBO  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-03-13

#endif
      IMPLICIT LOGICAL (L)
      CHARACTER CHEADER*400
#include "fcttim.h"

!---------------------------------------------------------------------

!     QUANTITIES/UNITS IN THE DATA FILE :

!     DECD     - DECIMAL DATE
!     IDATE    - DATE OF DATA (FORMAT YYYYMMDD)
!     ITIM     - HOUR OF DATA (HHMM)
!     ISLOT    - DUMMY
!     ZSRF     - SOLAR DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     I        - INDEX
!     ZTRF     - LONGWAVE DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     I        - INDEX
!     ZR30     - PRECIPITATION FLUX (KG/M**2/1800 S)
!     I        - INDEX
!     ZTM      - 30-METRES TEMPERATURE (K)
!     I        - INDEX
!     ZUM      - 30-METRES LAT COMPONENT OF WIND (M/S)
!     ZVM      - 30-METRES MER COMPONENT OF WIND (M/S)
!     I        - INDEX
!     ZPS      - SURFACE PRESSURE (PA)
!     I        - INDEX
!     ZQM      - 30-METRES MOISTURE (KG/KG)
!     I        - INDEX

!---------------------------------------------------------------------

!     0. OPENS FILE AND READ HEADER

      OPEN(NULFOR,FILE='forcing',STATUS='OLD')
      READ(NULFOR,'(A)')CHEADER
      READ(NULFOR,'(A)')CHEADER

!     1. READ DATA 

      IC=0
      ZTIMEN=RTIMST+NSTOP*TSTEP

      DTIMFC=1800
!C
!C MEASUREMENT LEVEL = 30 M, DISPLACEMENT IS A FUNCTION OF WIND SPEED
!C ACCORDING TO BOSVELD (1997), BUT TAKEN TO BE 2/3 OF CANOPY HEIGHT (18
!C M) HERE
!
      ZPHISTA=30.-12.

      RALT = ZPHISTA
      INPT=NINT(TSTEP/DTIMFC)+2
      DO J=1,JPSTPFC
        READ (NULFOR,*,END=300) ZDOY,IDATE,ITIMF,IDUM,ZSRF,IDUM,ZTRF,&
     &                        IDUM,ZR30,IDUM,ZTM1,IDUM,ZUM1,ZVM1,IDUM,&
     &                        ZPS,IDUM,ZQM1

        IYYYY=IDATE
        ICCAA=NCCAA(IYYYY)
        IMM=NMM(IYYYY)
        IDD=NDD(IYYYY)
        IHOURF=ITIMF/100
        IMINF=ITIMF-100*IHOURF
        ISS=(IHOURF*60+IMINF)*60
        ZTIMC=RTIME(ICCAA,IMM,IDD,ISS)
!===================================================================
! >>>>   IF THE MODEL TIME STEP IS LARGER THAN THAT OF THE
! >>>>   OBSERVATIONS MORE DATA HAVE TO BE STORED FOR THE 
! >>>>   COMPUTATION OF THE LAST MODEL TIME STEP:

! >>>>   *** ZTIMEN + INPT*DTIMFC *** 

! >>>>   INPT=(MODEL TIME STEP)/(DATA SAMPLING) + 1
!====================================================================
        IF (ZTIMC.GE.(RTIMST-DTIMFC).AND.&
     &    ZTIMC.LE.(ZTIMEN+INPT*DTIMFC)) THEN
          IF (IC.EQ.0) THEN
            IDATST=IDATE
            ITIMST=ITIMF
            RTSTFC=ZTIMC
          ENDIF
!PV
          IF (LDBGS1) THEN
            WRITE(NULOUT,*) ' IC,IDATE,ITIMF= ',&
     &                        IC,IDATE,ITIMF
            WRITE(NULOUT,*) ' IHOURF,IMINF= ',IHOURF,IMINF
            WRITE(NULOUT,*) IDATE,ITIMF,ZUM1,ZVM1,ZTM1,ZQM1,&
     &                          ZPS,ZSRF,ZTRF,ZR30 
          ENDIF
          IC=IC+1
          UFI(1,IC)=ZUM1
          VFI(1,IC)=ZVM1
          TFI(1,IC)=ZTM1
          QFI(1,IC)=ZQM1
          PSFI(1,IC)=ZPS
          SRFFI(1,IC)=ZSRF
          TRFFI(1,IC)=ZTRF

!     DISTINCTION BETWEEN RAINFALL AND SNOWFALL 

          ZTCR=RTT+1.

          IF (TFI(1,IC).GT.ZTCR) THEN
            R30FI(1,IC)=ZR30/DTIMFC
            S30FI(1,IC)=0.
          ELSE
            R30FI(1,IC)=0.
            S30FI(1,IC)=ZR30/DTIMFC
          ENDIF
          R30FI_C(1,IC)=0.
          S30FI_C(1,IC)=0.
        ENDIF
      ENDDO
      WRITE(NULOUT,*) " WARNING IN ROUTINE SUFSPEULD"
      WRITE(NULOUT,*) " PROBABLY THE FORCING DATA IS TOO BIG"
      WRITE(NULOUT,*) " ------------------------------------"
      WRITE(NULOUT,*) " INCREASE DIMENSION (JPSTPFC) IN yomforc.h"
 300  CONTINUE

      IF (IC.EQ.0) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFMOBI"
        WRITE(NULOUT,*)&
     &      " FORCING DATA DOES NOT MATCH INTEGRATION PERIOD"
        WRITE(NULOUT,*) " RUN STARTS AT DATE ",NINDAT," TIME ",&
     &                   NSSSSS 
        WRITE(NULOUT,*) " FORCING DATA ENDS AT DATE ",IDATE,&
     &                 " TIME ",ITIMF
        STOP
      ENDIF

      IF (RTSTFC.GT.RTIMST) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFSPEULD"
        WRITE(NULOUT,*) " RUN STARTS EARLIER THAN FORCING DATA"
        WRITE(NULOUT,*) " RUN STARTS AT DATE ",NINDAT," TIME ",&
     &                   NSSSSS 
        WRITE(NULOUT,*) " FORCING DATA STARTS AT DATE ",IDATST,&
     &                 " TIME ",ITIMST
        STOP
      ENDIF

      NSTPFC=IC
      WRITE(NULOUT,*) " FORCING DATA READ FROM ",IDATST,"  ",ITIMST,&
     &                " FOR ",NSTPFC," FORCING STEPS"

      RETURN
      END SUBROUTINE SUFSPEULD
