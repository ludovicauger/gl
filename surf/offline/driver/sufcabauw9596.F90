      SUBROUTINE SUFCABAUW9596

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

!**** *SUFCABAUW9596  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                          FOR THE CABAUW SITE (PILPS VERSION R23)

!     PURPOSE.
!     --------
!        Initialize the module YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFCABAUW9596

!     EXPLICIT ARGUMENTS :  
!     --------------------

!     IMPLICIT ARGUMENTS :
!     --------------------
!        SEE MODULES ABOVE

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------
!        PEDRO VITERBO  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-12-15

#endif
      IMPLICIT LOGICAL (L)
      character*1 cdum
#include "fcttim.h"

!---------------------------------------------------------------------

!     QUANTITIES/UNITS IN THE DATA FILE :

!    YYMMDD :    ( 3I2.2) : Year/Month/Day
!      HHMN : (1X, 2I2.2) : Hours/Minutes (UTC, centre of interval
!     DAYNR : (1X,  F6.2) : Fractional day number
!  1   SF20 : (1X,  F4.1) : Blended wind speed 20 m         m/s
!  2   IF20 : (1X,    I1) : Selection indicator SF20           
!  3   SD20 : (1X,    I3) : Blended wind direction 20 m     deg
!  4   ID20 : (1X,    I1) : Selection indicator SD20           
!  5   ST20 : (1X,  F5.1) : Blended temperature 20 m          C
!  6   IT20 : (1X,    I1) : Selection indicator ST20           
!  7   SQ20 : (1X,  F4.1) : Blended specific hum. 20 m     g/Kg
!  8   IQ20 : (1X,    I1) : Selection indicator SQ20           
!  9   SSRD : (1X,    I3) : Blended solar rad. (down)      W/m2
! 10   ISRD : (1X,    I1) : Selection indicator SSRD           
! 11   STRD : (1X,    I3) : Blended thermal rad. (down)    W/m2
! 12   ITRD : (1X,    I1) : Selection indicator STRD           
! 13 SRAINL : (1X,  F5.2) : Blended large scale precip.      mm
! 14 SRAINC : (1X,  F5.2) : Blended convective precip.       mm
! 15  IRAIN : (1X,    I1) : Selection indicator SRAINL/SRAINC  
! 16   SUST : (1X,  F4.2) : Blended friction velocity       m/s
! 17   IUST : (1X,    I1) : Selection indicator SUST           
! 18    SH0 : (1X,    I4) : Blended sensible heat flux     W/m2
! 19    IH0 : (1X,    I1) : Selection indicator SH0            
! 20    SLE : (1X,    I4) : Blended latent heat flux       W/m2
! 21    ILE : (1X,    I1) : Selection indicator SLE            
! 22   STRU : (1X,    I3) : Blended thermal rad. (up)      W/m2
! 23   ITRU : (1X,    I1) : Selection indicator STRU           
! 24    SQN : (1X,    I4) : Blended net radiation (total)  W/m2
! 25    IQN : (1X,    I1) : Selection indicator SQN            
! 26    SG0 : (1X,    I4) : Blended ground heat flux       W/m2
! 27    IG0 : (1X,    I2) : Selection indicator SG0            
! 28     G5 : (1X,    I5) : Ground heat flux 5 cm deep     W/m2
! 29    G10 : (1X,    I5) : Ground heat flux 10 cm deep    W/m2
! 30    TS0 : (1X,  F7.1) : Soil temperature 0 cm deep        C
! 31    TS2 : (1X,  F7.1) : Soil temperature 2 cm deep        C
! 32   SRDD : (1X,    I5) : Diffuse solar radiation (down) W/m2
! 33  PRESS : (1X,  F8.1) : Surface pressure                 Pa

!---------------------------------------------------------------------

!     0. OPENS FILE 

      OPEN(NULFOR,FILE='forcing',STATUS='OLD')

!     1. READ DATA 

      zd2r=asin(1.)/90.
      IC=0
      ZTIMEN=RTIMST+NSTOP*TSTEP

      dtimfc=1800.
      zphista=20.


      RALT = ZPHISTA
      INPT=NINT(TSTEP/DTIMFC)+2

      READ (NULFOR,'(a)') cdum
      READ (NULFOR,'(a)') cdum

      READ: DO

        READ (NULFOR,*,END=300) idate,itimf,zjul,ZSF20,if20,ZSD20,ID20&
     &   ,ZST20,IT20,ZSQ20,IQ20,ZSSRD,ZISRD,ZSTRD,ITRD,ZSRAINL,ZSRAINC&
     &   ,IDUM,ZDUM,IDUM,ZDUM,IDUM,ZDUM,IDUM,ZDUM,IDUM,ZDUM,IDUM,ZDUM&
     &   ,IDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZPS

        IYYYY=19000000+IDATE
        ICCAA=NCCAA(IYYYY)
        IMM=NMM(IYYYY)
        IDD=NDD(IYYYY)
        IHOURF=ITIMF/100
        IMINF=MOD(ITIMF,100)
        ISS=(IHOURF*60+IMINF)*60
        ZTIMC=RTIME(ICCAA,IMM,IDD,ISS)
!===================================================================
! >>>>   IF THE MODEL TIME STEP IS LARGER THAN THAT OF THE
! >>>>   OBSERVATIONS MORE DATA HAVE TO BE STORED FOR THE 
! >>>>   COMPUTATION OF THE LAST MODEL TIME STEP:

! >>>>   *** ZTIMEN + INPT*DTIMFC *** 

! >>>>   INPT=(MODEL TIME STEP)/(DATA SAMPLING) + 2
!====================================================================
        IF (ZTIMC >= (RTIMST-DTIMFC).AND.&
     &    ZTIMC <= (ZTIMEN+INPT*DTIMFC)) THEN
          IF (IC.EQ.0_JPRB) THEN
            IDATST=IDATE
            ITIMST=ITIMF
            RTSTFC=ZTIMC
          ENDIF
          IF (LDBGS1) THEN
            WRITE(NULOUT,*) ' IC,IDATE,ITIMF= ',&
     &                        IC,IDATE,ITIMF
            WRITE(NULOUT,*) ' IHOURF,IMINF= ',IHOURF,IMINF
            WRITE(NULOUT,*) IDATE,ITIMF,ZSF20,ZANG,ZST20,ZSQ20,&
     &                          ZPS,ZSSRD,ZSTRD,ZSRAINL,ZSRAINC 
          ENDIF
          IC=IC+1
! WMO (speed,direction) to (u,v)
          zang=ZD2R*(270.-zsd20)
          UFI(1,IC)=ZSF20*COS(ZANG)
          VFI(1,IC)=ZSF20*SIN(ZANG)
! C to K
          TFI(1,IC)=ZST20+RTT
! g/kg to kg/kg
          QFI(1,IC)=ZSQ20/1000.
          PSFI(1,IC)=ZPS
          SRFFI(1,IC)=ZSSRD
          TRFFI(1,IC)=ZSTRD

!     DISTINCTION BETWEEN RAINFALL AND SNOWFALL and mm/30 min to kg m-2 s

          ZTCR=RTT

          IF (TFI(1,IC) > ZTCR) THEN
            R30FI(1,IC)  =ZSRAINL/dtimfc
            R30FI_C(1,IC)=ZSRAINC/dtimfc
            S30FI(1,IC)  =0.
            S30FI_C(1,IC)=0.
          ELSE
            R30FI(1,IC)  =0.
            R30FI_C(1,IC)=0.
            S30FI(1,IC)  =ZSRAINL/dtimfc
            S30FI_C(1,IC)=ZSRAINC/dtimfc
          ENDIF
        ENDIF
      ENDDO READ
      WRITE(NULOUT,*) " WARNING IN ROUTINE SUFCABAUW9596"
      WRITE(NULOUT,*) " PROBABLY THE FORCING DATA IS TOO BIG"
      WRITE(NULOUT,*) " ------------------------------------"
      WRITE(NULOUT,*) " INCREASE DIMENSION (JPSTPFC) IN yomforc.h"
 300  CONTINUE

      IF (IC == 0) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFCABAUW9596"
        WRITE(NULOUT,*)&
     &      " FORCING DATA DOES NOT MATCH INTEGRATION PERIOD"
        WRITE(NULOUT,*) " RUN STARTS AT DATE ",NINDAT," TIME ",&
     &                   NSSSSS 
        WRITE(NULOUT,*) " FORCING DATA ENDS AT DATE ",IDATE,&
     &                 " TIME ",ITIMF
        STOP
      ENDIF

      IF (RTSTFC > RTIMST) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFCABAUW9596"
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
      END SUBROUTINE SUFCABAUW9596
