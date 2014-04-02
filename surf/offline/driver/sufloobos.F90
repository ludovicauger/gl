SUBROUTINE SUFLOOBOS

USE YOMFORC1S, ONLY : JPSTPFC  ,UFI      ,VFI      ,TFI      ,&
     &            QFI      ,PSFI     ,SRFFI    ,TRFFI    ,R30FI    ,&
     &            S30FI    ,R30FI_C  ,S30FI_C  ,DTIMFC   ,RTSTFC   ,&
     &            NSTPFC
USE YOMRIP   , ONLY : RTIMTR
USE YOMCT01S , ONLY : NSTOP    ,NSTART
USE YOMCST   , ONLY : RTT      ,RDAY     ,RG       ,RETV, RLVTT, RLSTT
USE YOMLUN1S , ONLY : NULOUT   ,NULFOR   ,NULNAM
USE YOMDYN1S , ONLY : TSTEP
USE YOMLOG1S , ONLY : NDIMCDF  ,NACCUR
USE YOMGF1S  , ONLY : RALT     ,RZUV
USE YOMGC1S  , ONLY : LMASK
USE YOMDPHY  , ONLY : NPOI,    NLON      ,NLAT     ,NLALO
! from marita 2 unused undefined variable VFCVT VFZ0FVTB, deleted 
!USE YOMGPD1S , ONLY : VFZ0FVTB,   VFGEO, VFCVT

USE YOMGPD1S , ONLY : VFGEO, VFZ0F
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,&
     &            R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,&
     &            RTWAT_RTICE_R, RTICECU, RTWAT_RTICECU_R

USE PARKIND1  ,ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *SUFCDF  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                  FOR THE LOOBOS SITE

!     PURPOSE.
!     --------
!        Initialize the module YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFLOOBOS*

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
!        SEBASTIEN LAFONT (ECMWF) : loobos site
!

#endif
IMPLICIT NONE
CHARACTER*100 CDUM



!* Other variables
INTEGER(KIND=JPIM) :: IFHR,IFMIN,IFSS,IDATST,ISTHR,ISTMIN,ISTSS,&
     &       ITIMST,IRDST,JT,NMX,NMY,NHORI,IVAR,JL,JVT,ZVT
REAL(KIND=JPRB) :: ZFORREF,ZFORST,ZFORLS,ZTSTRT,ZTIMEN,ZFCEN,&
     &       ZFAC,ZDZ,ZQS,ZCOR,ZRH,ZT
LOGICAL LWIND2D

INTEGER(KIND=JPIM) :: IC
REAL(KIND=JPRB) :: ZSWDOWN,ZLWDOWN,ZPRECIP,ZTAIR,ZWIND,ZPSURF,ZQAIR


#include "fcttim.h"
#include "namforc1s.h"
#include "fcttre.h"

!---------------------------------------------------------------------

!     QUANTITIES/UNITS IN THE DATA FILE :

! ALTERRA header for 5 tests sites 
!30 min step, Tairfilled K, Qairfilled g kg-1, Ufilled m s-1, 
!Pfilled hPa, prec mm s-1 , Swfilled W m-2   ,Lwfilled W m-2
!---------------------------------------------------------------------
!
!     0.0 READ NAMLIST NAMFORC

NSTPFC=17520
IC=0
!ZTIMEN=RTIMST+NSTOP*TSTEP
!write(6,*) 'rtimst',rtimst
!write(6,*) 'ztimen',ztimen
!write(6,*) 'ztimc line 3 forcing',RTIME(2003,01,01,0)
DTIMFC=1800.
ZPHISTA=2._JPRB ! height temperature measurement
ZUV=2._JPRB     ! height wind measurement
ZDISPL=0._JPRB !displacement height
RTSTFC=RTIME(2003,1,1,0)

REWIND(NULNAM)
READ(NULNAM,NAMFORC)

!     0. OPENS FILE 

OPEN(NULFOR,FILE='forcing',STATUS='OLD')

!     1. READ DATA 


RALT = ZPHISTA-ZDISPL
RZUV = ZUV-ZDISPL

READ (NULFOR,'(a)') cdum

READ: DO
 READ (NULFOR,*,END=300) ZT,ZTAIR,ZQAIR,ZWIND,ZPSURF,ZPRECIP,ZSWDOWN,ZLWDOWN
  IC=IC+1

!unit conversion
! qair kg/kg
! pressure Pa

  UFI(1,IC)=MAX(ZWIND,0.01_JPRB)
  VFI(1,IC)=0._JPRB
  TFI(1,IC)=ZTAIR
  QFI(1,IC)=ZQAIR/1000
  PSFI(1,IC)=ZPSURF*100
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



WRITE(NULOUT,*) " WARNING IN ROUTINE SUFLOOBOS"
WRITE(NULOUT,*) " PROBABLY THE FORCING DATA IS TOO BIG"
WRITE(NULOUT,*) " ------------------------------------"
WRITE(NULOUT,*) " INCREASE DIMENSION (JPSTPFC) IN yomforc.h"

300 CONTINUE

!* interpolate wind to correct height
IF(RZUV.NE.RALT)THEN
  DO JL=1,NPOI 
    ZFAC=LOG((RALT)/VFZ0F(JL))/LOG((RZUV)/VFZ0F(JL))
    UFI(JL,1:NSTPFC)=ZFAC*UFI(JL,1:NSTPFC)
    VFI(JL,1:NSTPFC)=ZFAC*VFI(JL,1:NSTPFC)
  ENDDO
 WRITE(NULOUT,*)'SUFLOOBOS: WIND DATA INTERPOLATED FROM ',RZUV,&
     &     ' TO ',RALT,' M'
ENDIF


IF (IC == 0) THEN
  WRITE(NULOUT,*) " STOP IN ROUTINE SUFLOOBOS"
ENDIF

NSTPFC=IC
WRITE(NULOUT,*) " FORCING DATA READ FOR ",NSTPFC," FORCING STEPS"
   
    
RETURN
END SUBROUTINE SUFLOOBOS
