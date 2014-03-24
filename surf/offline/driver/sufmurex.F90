SUBROUTINE SUFMUREX

USE YOMFORC1S, ONLY : JPSTPFC  ,UFI      ,VFI      ,TFI      ,&
     &            QFI      ,PSFI     ,SRFFI    ,TRFFI    ,R30FI    ,&
     &            S30FI    ,R30FI_C  ,S30FI_C  ,DTIMFC   ,RTSTFC   ,&
     &            NSTPFC
USE YOMRIP   , ONLY : RTIMTR
USE YOMCT01S , ONLY : NSTOP    ,NSTART
USE YOMCST   , ONLY : RTT      ,RDAY     ,RG       ,RETV, RLVTT, RLSTT
USE YOMLUN1S , ONLY : NULOUT   ,NULFOR
USE YOMDYN1S , ONLY : TSTEP
USE YOMLOG1S , ONLY : NDIMCDF  ,NACCUR
USE YOMGF1S  , ONLY : RALT     ,RZUV
USE YOMGC1S  , ONLY : LMASK
USE YOMDPHY  , ONLY : NPOI,    NLON      ,NLAT     ,NLALO
! from marita 2 unused undefined variable VFCVT VFZ0FVTB, deleted 
!USE YOMGPD1S , ONLY : VFZ0FVTB,   VFGEO, VFCVT

USE YOMGPD1S , ONLY : VFGEO
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,&
     &            R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,&
     &            RTWAT_RTICE_R, RTICECU, RTWAT_RTICECU_R

USE PARKIND1  ,ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *SUFCDF  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                  FOR THE MUREX SITE (1995-1998)

!     PURPOSE.
!     --------
!        Initialize the module YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFMUREX*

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

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        JEAN-FRANCOIS MAHFOUF AND PEDRO VITERBO  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-03-13
!        BART VD HURK (KNMI): READING NETCDF INPUT
!        MARITA VOOGT (KNMI): SMOSREX

#endif
IMPLICIT NONE
CHARACTER*1000 CDUM

!* Other variables
INTEGER(KIND=JPIM) :: IFHR,IFMIN,IFSS,IDATST,ISTHR,ISTMIN,ISTSS,&
     &       ITIMST,IRDST,JT,NMX,NMY,NHORI,IVAR,JL,JVT,ZVT
REAL(KIND=JPRB) :: ZFORREF,ZFORST,ZFORLS,ZTSTRT,ZTIMEN,ZFCEN,&
     &       ZFAC,ZDZ,ZQS,ZCOR,ZRH
LOGICAL LWIND2D

INTEGER(KIND=JPIM) :: IC
REAL(KIND=JPRB) :: ZSWDOWN,ZLWDOWN,ZPRECIP,ZTAIR,ZWIND,ZPSURF,ZQAIR


#include "fcttim.h"
#include "namforc1s.h"
#include "fcttre.h"

!---------------------------------------------------------------------

!     QUANTITIES/UNITS IN THE DATA FILE :

!  SWdown:units = "W/m2";long_name = "Downward shortwave radiation";
!  LWdown:units = "W/m2";long_name = "Downward longwave radiation";
!  Precip:units = "kg/m2s";long_name = "Precipitation";
!  Tair:units = "K";long_name = "2m Temperature";
!  Wind:units = "m/s";long_name = "10m Wind speed";
!  PSurf:units = "Pa";long_name = "Surface pressure";
!  Qair:units = "kg/kg";long_name = "2m Specific humidity";

!---------------------------------------------------------------------

!     0. OPENS FILE 
OPEN(NULFOR,FILE='forcing',STATUS='OLD')

!     1. READ DATA 

NSTPFC=69985

IC=0
!ZTIMEN=RTIMST+NSTOP*TSTEP
!write(6,*) 'rtimst',rtimst
!write(6,*) 'ztimen',ztimen
!write(6,*) 'ztimc line 3 forcing',RTIME(2003,01,01,0)
DTIMFC=1800.
ZPHISTA=2.
RTSTFC=RTIME(1995,1,1,0)
! Marita: RTIMST is de start van het model, dat is RTIME(2003,01,01,0) (zie
!sucst met nindat is $yy0101, nssss is 0 (eldas_iter.sc)). De start van model en
!forcering is dus gelijk, dat levert geen problemen op.
!Eind model ZTIMEN=RTIMST+NSTOP*TSTEP=RTIME(2004,01,01,0) en dat is ook de
!eindtijd van de forcering. levert geen problemen op. 

RALT = ZPHISTA
READ (NULFOR,'(a)') cdum
READ: DO

  READ (NULFOR,*,END=300) ZSWDOWN,ZLWDOWN,ZPRECIP,ZTAIR,ZWIND,ZPSURF,ZQAIR
! WRITE (6,*) 'sufmurex, reading line',IC,ZSWDOWN,ZLWDOWN,ZPRECIP,ZTAIR,ZWIND,ZPSURF,ZQAIR
  IC=IC+1
  UFI(1,IC)=MAX(ZWIND,0.01_JPRB)
  VFI(1,IC)=0._JPRB
  TFI(1,IC)=ZTAIR
  QFI(1,IC)=ZQAIR
  PSFI(1,IC)=ZPSURF
  SRFFI(1,IC)=ZSWDOWN
  TRFFI(1,IC)=ZLWDOWN
  
!     DISTINCTION BETWEEN RAINFALL AND SNOWFALL 
  IF (TFI(1,IC) > RTT)THEN
    R30FI(1,IC)  =ZPRECIP
    S30FI(1,IC)  =0._JPRB
  ELSE
    R30FI(1,IC)  =0._JPRB
    S30FI(1,IC)  =ZPRECIP
  ENDIF

  R30FI_C(1,IC)=0._JPRB
  S30FI_C(1,IC)=0._JPRB

!write (6,*) ic, ufi(1,IC),vfi(1,IC),tfi(1,IC),qfi(1,IC),psfi(1,IC),srffi(1,IC),&
! & trffi(1,IC),r30fi(1,IC),s30fi(1,IC)



ENDDO READ
WRITE(NULOUT,*) " WARNING IN ROUTINE SUFMUREX"
WRITE(NULOUT,*) " PROBABLY THE FORCING DATA IS TOO BIG"
WRITE(NULOUT,*) " ------------------------------------"
WRITE(NULOUT,*) " INCREASE DIMENSION (JPSTPFC) IN yomforc.h"

300 CONTINUE

IF (IC == 0) THEN
  WRITE(NULOUT,*) " STOP IN ROUTINE SUFMUREX"
ENDIF

NSTPFC=IC
WRITE(NULOUT,*) " FORCING DATA READ FOR ",NSTPFC," FORCING STEPS"
   
    
RETURN
END SUBROUTINE SUFMUREX
