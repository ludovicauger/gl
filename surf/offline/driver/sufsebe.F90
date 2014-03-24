      SUBROUTINE SUFSEBE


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

!**** *SUFMOBI  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                   FOR THE SEBEX SITE

!     PURPOSE.
!     --------
!        Initialize the common block YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFSEBE*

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

!     IDATE    - DATE OF DATA (FORMAT YYYYMMDD)
!     ITIM     - HOUR OF DATA (HHMM)
!     ZUM      - TWO-METRES LAT COMPONENT OF WIND (M/S)
!     ZVM      - TWO-METRES MER COMPONENT OF WIND (M/S)
!     ZTM      - TWO-METRES TEMPERATURE (K)
!     ZQM      - TWO-METRES MOISTURE (KG/KG)
!     ZPS      - SURFACE PRESSURE (PA)
!     ZSRF     - SOLAR DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     ZTRF     - LONGWAVE DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     ZR30     - PRECIPITATION FLUX (KG/M**2/S)

!---------------------------------------------------------------------

!     0. OPENS FILE AND READ HEADER

      OPEN(NULFOR,FILE='forcing',STATUS='OLD')
      READ(NULFOR,'(A)')CHEADER

!     1. READ DATA 

      IC=0
      ZTIMEN=RTIMST+NSTOP*TSTEP

      DTIMFC=3600
!
! SITES IS THE SEBEX SAVANNAH SITE
!
      ZPHISTA=12._JPRB

      RALT = ZPHISTA
      INPT=NINT(TSTEP/DTIMFC)+2
      DO J=1,JPSTPFC
        READ (NULFOR,*,END=300) ZDOY,IDATE,ITIMF,IDUM,ZUM1,ZQM1K,ZTM1C,&
     &                          ZTRF,ZSRF,ZR60
!
! UNIT CONVERSION: SPEC.HUM TO KG/KG, TEMP TO K, PREC TO MM/S
!
        ZVM1=0._JPRB
        ZQM1=ZQM1K/1000._JPRB
        ZTM1=ZTM1C+RTT
        ZR30=ZR60/3600._JPRB
        ZPS=100000.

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
            R30FI(1,IC)=ZR30
            S30FI(1,IC)=0._JPRB
          ELSE
            R30FI(1,IC)=0._JPRB
            S30FI(1,IC)=ZR30
          ENDIF
          R30FI_C(1,IC)=0._JPRB
          S30FI_C(1,IC)=0._JPRB
        ENDIF
      ENDDO
      WRITE(NULOUT,*) " WARNING IN ROUTINE SUFSEBE"
      WRITE(NULOUT,*) " PROBABLY THE FORCING DATA IS TOO BIG"
      WRITE(NULOUT,*) " ------------------------------------"
      WRITE(NULOUT,*) " INCREASE DIMENSION (JPSTPFC) IN yomforc.h"
 300  CONTINUE

      IF (IC.EQ.0) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFSEBE"
        WRITE(NULOUT,*)&
     &      " FORCING DATA DOES NOT MATCH INTEGRATION PERIOD"
        WRITE(NULOUT,*) " RUN STARTS AT DATE ",NINDAT," TIME ",&
     &                   NSSSSS 
        WRITE(NULOUT,*) " FORCING DATA ENDS AT DATE ",IDATE,&
     &                 " TIME ",ITIMF
        STOP
      ENDIF

      IF (RTSTFC.GT.RTIMST) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFSEBE"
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
      END SUBROUTINE SUFSEBE
