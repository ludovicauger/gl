      SUBROUTINE SUFLAKE


      USE YOMFORC1S  , ONLY : JPSTPFC  ,UFI      ,VFI      ,TFI      ,&
     &            QFI      ,PSFI     ,SRFFI    ,TRFFI    ,R30FI    ,&
     &            S30FI    ,R30FI_C  ,S30FI_C  ,DTIMFC   ,RTSTFC   ,&
     &            NSTPFC
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS   ,RTIMST
      USE YOMCT01S , ONLY : NSTOP
      USE YOMCST   , ONLY : RTT      ,RDAY
      USE YOMLUN1S , ONLY : NULOUT   ,NULFOR, NULNAM
      USE YOMDYN1S , ONLY : TSTEP
      USE YOMLOG1S , ONLY : LDBGS1
      USE YOMGF1S  , ONLY : RALT
      USE PARKIND1 , ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *SUFLAKE  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                   FOR THE LAKE SITEs

!     PURPOSE.
!     --------
!        Initialize the common block YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFSAHEL*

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
!        GIANPAOLO BALSAMO  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 08-08-13

#endif
      IMPLICIT LOGICAL (L)
      CHARACTER CHEADER*400
#include "fcttim.h"
#include "namforc1s.h"

!---------------------------------------------------------------------

!     QUANTITIES/UNITS IN THE DATA FILE :

!     IDATE    - DATE OF DATA (FORMAT YYYYMMDD)
!     ITIME    - BASELINE HOUR OF DATA (HHMM)
!     ITIMF    - FORECAST HOUR OF DATA (HH)
!     ZUM      - LOWEST LEVEL U COMPONENT OF WIND (M/S)
!     ZVM      - LOWEST LEVEL V COMPONENT OF WIND (M/S)
!     ZTM      - LOWEST LEVEL TEMPERATURE (K)
!     ZQM      - LOWEST LEVEL MOISTURE (KG/KG read as G/KG)
!     ZPS      - LOG SURFACE PRESSURE (PA)
!     ZSRF     - SOLAR DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     ZTRF     - LONGWAVE DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     ZR30     - PRECIPITATION FLUX (KG/M**2/S read as mm/h)

!---------------------------------------------------------------------

!     0. OPENS FILE AND READ HEADER

      OPEN(NULFOR,FILE='forcing',STATUS='OLD')
!     READ(NULFOR,'(A)')CHEADER

!     1. READ DATA 

      IC=0
      ZTIMEN=RTIMST+NSTOP*TSTEP

      DTIMFC=10800
      ZPHISTA=10.0
      
      REWIND(NULNAM)
      READ(NULNAM,NAMFORC)

      PRINT *,"Height of forcing [m]:",ZPHISTA
      

      RALT = ZPHISTA
      INPT=NINT(TSTEP/DTIMFC)+2
      DO J=1,JPSTPFC
! date time step strd lnsp q lsp ssrd sf t u v

        READ (NULFOR,*,END=300) IDATE,ITIME,ITIMF,ZTRF,ZPS,ZQM1,ZR30,ZSRF,ZS30,ZTM1,ZUM1,ZVM1

        IYYYY=IDATE
        ICCAA=NCCAA(IYYYY)
        IMM=NMM(IYYYY)
        IDD=NDD(IYYYY)
        IHOURF=ITIME/100+ITIMF
        IMINF=0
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
            PRINT *,"HERE: IDATST=",IDATST
            PRINT *,"HERE: ITIMST=",ITIMST
            PRINT *,"HERE: RTSTFC=",RTSTFC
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
          QFI(1,IC)=ZQM1/1000. ! in ascii was in g/kg
          PSFI(1,IC)=ZPS
          SRFFI(1,IC)=ZSRF
          TRFFI(1,IC)=ZTRF

!     DISTINCTION BETWEEN RAINFALL AND SNOWFALL 

          ZTCR=RTT+1.

!         IF (TFI(1,IC).GT.ZTCR) THEN
            R30FI(1,IC)=ZR30/3600.
            S30FI(1,IC)=ZS30/3600.
!         ELSE
!           R30FI(1,IC)=0.
!           S30FI(1,IC)=ZR30
!         ENDIF
          R30FI_C(1,IC)=0.
          S30FI_C(1,IC)=0.
        ENDIF
      ENDDO
      WRITE(NULOUT,*) " WARNING IN ROUTINE SUFSAHEL"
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
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFSAHEL"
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
      END SUBROUTINE SUFLAKE
