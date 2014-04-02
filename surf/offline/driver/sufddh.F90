      SUBROUTINE SUDDH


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
      USE PARKIND1 , ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *SUFDDH  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                   FOR THE DDH SITEs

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
      CHARACTER DATETIME*10
#include "fcttim.h"

!---------------------------------------------------------------------

!     QUANTITIES/UNITS IN THE DATA FILE :

!     IDATETIME- DATE OF DATA (FORMAT YYYYMMDDHH)
!     ZPS      - SURFACE PRESSURE (PA)
!     ZUM      - LOWEST LEVEL U COMPONENT OF WIND (M/S)
!     ZVM      - LOWEST LEVEL V COMPONENT OF WIND (M/S)
!     ZTM      - LOWEST LEVEL TEMPERATURE (K)
!     ZQM      - LOWEST LEVEL MOISTURE (KG/KG)
!     ZSRF     - SOLAR DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     ZTRF     - LONGWAVE DOWNWARD RADIATION AT THE SURFACE (W/M**2)
!     ZR30     - RAINFALL FLUX (KG/M**2/S)
!     ZS30     - SNOWFALL FLUX (KG/M**2/S)

!---------------------------------------------------------------------

!     0. OPENS FILE AND READ HEADER

      OPEN(NULFOR,FILE='forcing',STATUS='OLD')

!     1. READ DATA 

      IC=0
      ZTIMEN=RTIMST+NSTOP*TSTEP

      DTIMFC=3600
!
      ZPHISTA=10.

      RALT = ZPHISTA
      INPT=NINT(TSTEP/DTIMFC)+2
      DO J=1,JPSTPFC
! date time step strd lnsp q lsp ssrd sf t u v

        READ (NULFOR,*,END=300) IDATETIME,ZPS,ZUM1,ZVM1,ZTM1,ZQM1,ZSRF,ZTRF,ZR30,ZS30
         
        ICCAA=INT(IDATETIME/1000000)
        IMM=INT((IDATETIME-ICCAA*1000000)/10000)
        IDD=INT((IDATETIME-ICCAA*1000000-IMM*10000)/100)
        IHOURF=INT((IDATETIME-ICCAA*1000000-IMM*10000-IDD*100))
        IDATE=ICCAA*10000+IMM*100+IDD
        ITIMF=IHOURF*3600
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

        ZTCR=RTT+1.
        R30FI(1,IC)=ZR30
        S30FI(1,IC)=ZS30
        R30FI_C(1,IC)=0.
        S30FI_C(1,IC)=0.
      ENDDO
300 CONTINUE
      RETURN
      END SUBROUTINE SUDDH
