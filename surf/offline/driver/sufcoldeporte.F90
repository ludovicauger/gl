    SUBROUTINE SUFCOLDEPORTE


      USE YOMFORC1S  , ONLY : JPSTPFC  ,UFI      ,VFI      ,TFI      ,&
     &            QFI      ,PSFI     ,SRFFI    ,TRFFI    ,R30FI    ,&
     &            S30FI    ,R30FI_C  ,S30FI_C  ,DTIMFC   ,RTSTFC   ,&
     &            NSTPFC
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS   ,RTIMST
      USE YOMCT01S , ONLY : NSTOP
      USE YOMCST   , ONLY : RTT      ,RDAY,  RMV   ,  RMD, RLVTT, RLSTT
      USE YOMLUN1S , ONLY : NULOUT   ,NULFOR, NULNAM
      USE YOMDYN1S , ONLY : TSTEP
      USE YOMLOG1S , ONLY : LDBGS1
      USE YOMGF1S  , ONLY : RALT, RZUV
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMLOG1S , ONLY : CFFORC
      USE YOETHF   , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5ALVCP, &
     &                      R5IES, R5ALSCP, RALVDCP, RTICE, RTWAT, RTWAT_RTICE_R, &
     &                      RTICECU, RTWAT_RTICECU_R, RALSDCP
      USE YOMDPHY  , ONLY : NPOI
      USE YOMGPD1S , ONLY : VFZ0F
      

!**** *SUFCOLDEPORTE  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                   FOR THE COL DE PORTE SITES (SNOWMIP1)... 

!     PURPOSE.
!     --------
!        Initialize the common block YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFMOBI*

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
!        SNOWMIP1 INSTRUCTIONS 
!        http://www.cnrm.meteo.fr/snowm

!     AUTHOR.
!     -------
!        EMANUEL DUTRA  02/2008

IMPLICIT NONE

! FORCING VARIABLES LOCAL
INTEGER (KIND=JPIM) :: DATE,YEAR,MONTH,DAY,HOUR
REAL (KIND=JPRB)    :: XSCRATH,SWDOWN, LWDOWN, SNOWF, RAINF, TAIR, WIND, RHAIR,RRPH

! OTHER LOCAL VARIABLES

INTEGER (KIND=JPIM)  :: IC, ZTIMEN, INPT, J, JL, ZTIMC
REAL  (KIND=JPRB)    :: ESAT, JDAY, ZFAC


#include "fcttim.h"
#include "fcttre.h"
#include "namforc1s.h"

!---------------------------------------------------------------------

!     NO HEADER IN FILE   
!     QUANTITIES/UNITS IN THE DATA FILES :

!     DAY     - FRACTIONAL JULIAN DAY
!     DATE    - YYYYMMDDHH
!     SWDOWN  - INCOMING SHORTWAVE RADIATION (W.m-2) 
!     LWDOWN  - INCOMING LONGWAVE RADIATION (W.m-2)  
!     Rainf   - RAINFALL RATE (kg.m-2.s-1)  
!     RRPH    - Precipitation phase (dimensionless, between 0 for rain and 1 for snow)
!     Tair    - AIR TEMPERATURE (K) 
!     Wind    - WINDSPEED  (m.s-1) 
!     RHair   - RELATIVE HUMIDITY WITH RESPECT TO WATER

!---------------------------------------------------------------------


!     1. READ DATA 

      IC=0

      ZTIMEN=RTIMST+NSTOP*TSTEP
      DTIMFC=3600. 

      REWIND(NULNAM)
      READ(NULNAM,NAMFORC)
      RALT = ZPHISTA
      RZUV = ZUV
      

      
      INPT=NINT(TSTEP/DTIMFC)+2

      OPEN(NULFOR,FILE='forcing',STATUS='OLD')
      DO J=1,JPSTPFC
        READ (NULFOR,*,END=300) XSCRATH,DATE,SWDOWN, LWDOWN, &
                                RAINF,RRPH,TAIR, WIND, RHAIR

        HOUR=MOD(DATE,100)
        DAY=MOD((DATE-HOUR)/100,100)
        YEAR=DATE/1000000
        MONTH=MOD(DATE/10000,100)
        
        
        ZTIMC=RTIME(YEAR,MONTH,DAY,HOUR*3600_JPIM) 
        
        PRINT*,YEAR,MONTH,DAY,HOUR,ZTIMC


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
            RTSTFC=ZTIMC
	    ZTIMC=RTIME(YEAR,1,1,0) + (DAY-1)*RDAY 
          ENDIF


          IF (LDBGS1) THEN
          !  WRITE(NULOUT,*) YEAR, DAY, SWDOWN, LWDOWN, &
          !                  SNOWF, RAINF, TAIR, WIND, RHAIR
          ENDIF

          IC=IC+1
          UFI(1,IC)=0.
          VFI(1,IC)=WIND
          TFI(1,IC)=TAIR
          SRFFI(1,IC)=SWDOWN
          TRFFI(1,IC)=LWDOWN
          R30FI(1,IC)=RAINF*(1._JPRB - RRPH )
          S30FI(1,IC)=RAINF*RRPH
	  R30FI_C(1,IC)=0.
          S30FI_C(1,IC)=0.

          IF (CFFORC(1:3)=='CDP')  THEN
	    PSFI(1,IC)= 84000.
	  ENDIF
	  
	  

! TRANSFORM RELATIVE HUMIDITY TO SPECIFIC HUMIDITY	  
	  RHAIR = RHAIR / 100.
	  ESAT = FOEEWMO( TAIR )
	   
          QFI(1,IC) = (RMV/RMD * RHAIR * ESAT )/ &
                      ( PSFI(1,IC) - ( 1. - RMV/RMD) * RHAIR * ESAT )
	  

         ! CHECK WIND SPEED
	 IF( (VFI(1,IC)) < 0.1 )  VFI(1,IC) = 0.1 
	
        ENDIF
     ENDDO
      WRITE(NULOUT,*) " WARNING IN ROUTINE SUFSNOWMIP2"
      WRITE(NULOUT,*) " PROBABLY THE FORCING DATA IS TOO BIG"
      WRITE(NULOUT,*) " ------------------------------------"
      WRITE(NULOUT,*) " INCREASE DIMENSION (JPSTPFC) IN yomforc.h"
 300  CONTINUE


!!* And one more time step in forcing equal to last.
ZTIMC=RTIME(YEAR,1,1,0) + (DAY-1)*RDAY + 1800. 
IC=IC+1
UFI(1,IC)=0.
VFI(1,IC)=VFI(1,IC-1)
TFI(1,IC)=TFI(1,IC-1)
SRFFI(1,IC)=SRFFI(1,IC-1)
TRFFI(1,IC)=TRFFI(1,IC-1)
R30FI(1,IC)=R30FI(1,IC-1)
S30FI(1,IC)=S30FI(1,IC-1)
R30FI_C(1,IC)=0.
S30FI_C(1,IC)=0.
QFI(1,IC)=QFI(1,IC-1) 

!* interpolate wind to correct height
IF(RZUV.NE.RALT)THEN
  DO JL=1,NPOI 
    ZFAC=LOG((RALT)/VFZ0F(JL))/LOG((RZUV)/VFZ0F(JL))
    UFI(JL,1:NSTPFC)=ZFAC*UFI(JL,1:NSTPFC)
    VFI(JL,1:NSTPFC)=ZFAC*VFI(JL,1:NSTPFC)
  ENDDO
 WRITE(NULOUT,*)'SUFSNOWMIP: WIND DATA INTERPOLATED FROM ',RZUV,&
     &     ' TO ',RALT,' M'
ENDIF

      IF (IC.EQ.0) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFSNOWMIP2"
        WRITE(NULOUT,*)&
     &      " FORCING DATA DOES NOT MATCH INTEGRATION PERIOD"
        WRITE(NULOUT,*) " RUN STARTS AT DATE ",NINDAT," TIME ",&
     &                   NSSSSS 
        WRITE(NULOUT,*) " FORCING DATA ENDS AT YEAR ",YEAR,&
     &                 " JULIAN DAY ",DAY
        STOP
      ENDIF

      IF (RTSTFC.GT.RTIMST) THEN
        WRITE(NULOUT,*) " STOP IN ROUTINE SUFSNOWMIP2"
        WRITE(NULOUT,*) " RUN STARTS EARLIER THAN FORCING DATA"
        WRITE(NULOUT,*) " RUN STARTS AT DATE ",NINDAT," TIME ",&
     &                   NSSSSS 
        WRITE(NULOUT,*) " FORCING DATA ENDS AT YEAR ",YEAR,&
     &                 " JULIAN DAY ",DAY
      STOP
      ENDIF

      NSTPFC=IC
      WRITE(NULOUT,*) " FORCING DATA READ FROM ",YEAR,"  ",DAY,&
     &                " FOR ",NSTPFC," FORCING STEPS"

      RETURN
      END SUBROUTINE SUFCOLDEPORTE
