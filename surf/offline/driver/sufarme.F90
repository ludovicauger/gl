      SUBROUTINE SUFARME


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
!                   FOR THE ARME SITE

!     PURPOSE.
!     --------
!        Initialize the common block YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFARME*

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
#include "fcttim.h"

!---------------------------------------------------------------------

!     QUANTITIES/UNITS IN THE DATA FILE :

!     IDTIMFC  - TIME STEP OF THE ATMOSPHERIC FORCING DATA (S)
!     ZPHISTA   - GEOPOTENTIAL OF THE MEASURING LEVEL (M)
!     IDATE - DATE OF DATA (FORMAT YYMMDD)
!     ITIM - HOUR OF DATA (HHMM)
!     ZUM - TWO-METRES LAT COMPONENT OF WIND (M/S)
!     ZVM - TWO-METRES MER COMPONENT OF WIND (M/S)
!     ZTM - TWO-METRES TEMPERATURE (C)
!     ZQM - TWO-METRES MOISTURE (G/KG)
!     ZSRF - SOLAR DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     ZTRF - LONGWAVE DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     ZR30 - LARGE-SCALE PRECIPITATION FLUX (MM/30 MIN)
!     ZR30C - CONVECTIVE PRECIPITATION FLUX (MM/30 MIN)

!---------------------------------------------------------------------
      CHARACTER*255 CLINE

!     0. OPENS FILE 

      OPEN(NULFOR,FILE='forcing',STATUS='OLD')
      READ(NULFOR,'(A)')CLINE

!     1. READ DATA 

      IC=0
      ZTIMEN=RTIMST+NSTOP*TSTEP

      DTIMFC=3600.
      ZPHISTA=18.
      RALT = ZPHISTA
      INPT=NINT(TSTEP/DTIMFC)+2
      DO J=1,JPSTPFC
        READ (NULFOR,*,END=300) IDD,IMM,IYY,IHH,ZTM1,ZQM1,ZUM1,&
     &                          IZSRF,IZTRF,IZR60
!        DATE in yyyymmdd format
        IDATE=IDD+100*IMM+10000*(1900+IYY)
!        TIME, centrered (adding 30 minutes) to get midpoint value
        ZUTC=FLOAT(IHH)+.50
!        INTEGER to REALS
        ZSRF=IZSRF
        ZTRF=IZTRF
!        ARBITRARY surface pressure in hPa
        ZPS=1000.
!        V-wind to zero
        ZVM1=0.
!        UNIT CONVERSION      -      MM/60 MIN TO KG/M**2/S
        ZR30=IZR60/3600.
!        UNITS CONVERSION      -      C     TO  K
!                                     G/KG  TO  KG/KG
        ZTM1=ZTM1+RTT
        ZQM1=ZQM1*0.001
        ZPS=ZPS*100.

        IYYYY=IDATE
        ICCAA=NCCAA(IYYYY)
        IMM=NMM(IYYYY)
        IDD=NDD(IYYYY)
        IHOURF=INT(ZUTC)
        IMINF=60.*(ZUTC-FLOAT(IHOURF))
        ISS=(IHOURF*60+IMINF)*60
        ZTIMC=RTIME(ICCAA,IMM,IDD,ISS)
!===================================================================
! >>>>   IF THE MODEL TIME STEP IS LARGER THAN THAT OF THE
! >>>>   OBSERVATIONS MORE DATA HAVE TO BE STORED FOR THE 
! >>>>   COMPUTATION OF THE LAST MODEL TIME STEP:

! >>>>   *** ZTIMEN + INPT*DTIMFC *** 

! >>>>   INPT=(MODEL TIME STEP)/(DATA SAMPLING) + 2
!====================================================================
        IF (ZTIMC.GE.(RTIMST-DTIMFC).AND.&
     &    ZTIMC.LE.(ZTIMEN+INPT*DTIMFC)) THEN
          IF (IC.EQ.0) THEN
            IDATST=IDATE
            ITIMST=ITIMF
            RTSTFC=ZTIMC
          ENDIF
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

          ZTCR=274.15     

         IF (TFI(1,IC).GT.ZTCR) THEN
            R30FI(1,IC)=ZR30
            S30FI(1,IC)=0.
         ELSE
            R30FI(1,IC)=0.
            S30FI(1,IC)=ZR30
         ENDIF
          R30FI_C(1,IC)=0.
          S30FI_C(1,IC)=0.
        ENDIF
      ENDDO
      WRITE(NULOUT,*) " WARNING IN ROUTINE SUFARME"
      WRITE(NULOUT,*) " PROBABLY THE FORCING DATA IS TOO BIG"
      WRITE(NULOUT,*) " ------------------------------------"
      WRITE(NULOUT,*) " INCREASE DIMENSION (JPSTPFC) IN yomforc.h"
 300  CONTINUE

      IF (IC.EQ.0) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFARME"
        WRITE(NULOUT,*)&
     &      " FORCING DATA DOES NOT MATCH INTEGRATION PERIOD"
        WRITE(NULOUT,*) " RUN STARTS AT DATE ",NINDAT," TIME ",&
     &                   NSSSSS 
        WRITE(NULOUT,*) " FORCING DATA ENDS AT DATE ",IDATE,&
     &                 " TIME ",ITIMF
        STOP
      ENDIF

      IF (RTSTFC.GT.RTIMST) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFARME"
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
      END SUBROUTINE SUFARME
