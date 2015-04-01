SUBROUTINE SUFCDF

USE YOMFORC1S, ONLY : JPSTPFC  ,UFI      ,VFI      ,TFI      ,&
     &            QFI      ,PSFI     ,SRFFI    ,TRFFI    ,R30FI    ,&
     &            S30FI    ,R30FI_C  ,S30FI_C  ,DTIMFC   ,RTSTFC   ,&
     &            NSTPFC,DIMFORC
USE YOMRIP   , ONLY : RTIMTR
USE YOMCT01S , ONLY : NSTOP    ,NSTART
USE YOMCST   , ONLY : RTT      ,RDAY     ,RG       ,RETV, RLVTT, RLSTT
USE YOMLUN1S , ONLY : NULOUT   ,NULNAM
USE YOMDYN1S , ONLY : TSTEP
USE YOMLOG1S , ONLY : LDBGS1   ,NDIMCDF
USE YOMGF1S  , ONLY : RALT     ,RZUV
USE YOMGC1S  , ONLY : LMASK
USE YOMDPHY  , ONLY : NPOI,    NLON      ,NLAT     ,NLALO
USE YOMGPD1S , ONLY : VFZ0F,   VFGEO
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
     &            R4IES    ,R5LES    ,R5IES    ,RVTMP2   ,R5ALVCP  ,&
     &            R5ALSCP  ,RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,&
     &            RTWAT_RTICE_R, RTICECU, RTWAT_RTICECU_R
USE PARKIND1  ,ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *SUFCDF  * - ROUTINE TO SETUP THE ATMOSPHERIC FORCING DATA
!                  FROM NETCDF INPUT

!     PURPOSE.
!     --------
!        Initialize the common block YOMFORC

!**   INTERFACE.
!     ----------
!        *CALL* *SUFCDF*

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
!        BART VD HURK (KNMI): READING NETCDF INPUT

#endif
IMPLICIT NONE
#include "rdfvar.intfb.h"
#include "minmax.intfb.h"

CHARACTER CHEADER*400
CHARACTER*100 CNAME

!* Netcdf interface
!
REAL*4,ALLOCATABLE :: ZREAL3(:,:)
REAL*4,ALLOCATABLE :: ZLATI(:)
REAL*4,ALLOCATABLE :: ZLONI(:)
INTEGER ISTART3(3),ICOUNT3(3),IDUMAR(10)
INTEGER ISTART2(2),ICOUNT2(2)
INTEGER NCID,IERR,NIDLON,NILON,NIDLAT,NILAT,NIDTIM,NITIM,NVARID,IDUM,&
     &       NVARS,NDIM,NGATTS,IRECDIM

!* Other variables
REAL(KIND=JPRB),ALLOCATABLE :: ZSLMI(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZGEOPD(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZREAL3D(:,:)
INTEGER(KIND=JPIM) :: IFHR,IFMIN,IFSS,IDATST,ISTHR,ISTMIN,ISTSS,&
     &       ITIMST,IRDST,JT,NMX,NMY,NHORI,IVAR,JL
REAL(KIND=JPRB) :: ZFORREF,ZFORST,ZFORLS,ZTSTRT,ZFCEN,&
     &       ZFAC,ZDZ,ZQS,ZCOR,ZRH
LOGICAL LWIND2D,LCRAINF,LCSNOWF,&
     &	      LOINTP	! spatial interpolation (only when forcing = 2D)

#include "fcttim.h"
#include "namforc1s.h"
#include "netcdf.inc"
#include "fcttre.h"

!---------------------------------------------------------------------

! CONTENTS OF NETCDF FILE
!  lat:units = "degrees_north";long_name = "latitude";
!  lon:units = "degrees_east";long_name = "longitude";
!  time:units = "seconds";long_name = "Seconds since 19790101:00.00";
!  Tair:units = "K";long_name = "Temperature";
!  Qair:units = "kg/kg";long_name = "Specific humidity";
!  Wind_E:units = "m/s";long_name = "Wind speed u";
!  Wind_N:units = "m/s";long_name = "Wind speed v";
!  SWdown:units = "W/m2";long_name = "Downward shortwave radiation";
!  LWdown:units = "W/m2";long_name = "Downward longwave radiation";
!  Rainf:units = "kg/m2s";long_name = "Rainfall";
!  Snowf:units = "kg/m2s";long_name = "Snowfall";
!  PSurf:units = "Pa";long_name = "Pressure";

!---------------------------------------------------------------------

!     1. READ DATA PROPERTIES

ZPHISTA=2.
ZUV=10.0_JPRB
ZDTFORC=3600.

IFYYYY=1979
IFMM=1
IFDD=1
IFTIM=0

NDIMFORC=NDIMCDF
LOADIAB=.FALSE.

CFORCU   ='forcing'
CFORCV   ='forcing'
CFORCT   ='forcing'
CFORCQ   ='forcing'
CFORCP   ='forcing'
CFORCG   ='forcing'
CFORCRAIN='forcing'
CFORCSNOW='forcing'
CFORCSW  ='forcing'
CFORCLW  ='forcing'

REWIND(NULNAM)
READ(NULNAM,NAMFORC)

!! Move to modules ! 
DTIMFC =ZDTFORC
RALT = ZPHISTA
RZUV = ZUV
DIMFORC=NDIMFORC


LOINTP=.FALSE.
WRITE(NULOUT,*)'RALT = ',RALT
WRITE(NULOUT,*)'RZUV = ',RZUV
WRITE(NULOUT,*)'DTIMFC  = ',DTIMFC
WRITE(NULOUT,*)'DIMFORC  = ',DIMFORC


!* read forcing variables one by one
!* check presence of specific fields:
!* 2D wind , Convective Rain & Snow
NCID = NCOPN(CFORCU, NCNOWRIT, IERR)
LWIND2D=.FALSE.
CALL NCINQ(NCID, IDUM, NVARS, IDUM, IDUM, IERR)
DO IVAR=1,NVARS
  CALL NCVINQ(NCID,IVAR,CNAME,IDUM,IDUM,&
     &     IDUMAR,IDUM,IERR)
  IF(CNAME(1:6).EQ.'Wind_E')THEN
    LWIND2D=.TRUE.
  ENDIF
  IF(CNAME(1:6).EQ.'CRainf')THEN
    LCRAINF=.TRUE.
  ENDIF
  IF(CNAME(1:6).EQ.'CSnowf')THEN
    LCSNOWF=.TRUE.
  ENDIF
ENDDO
CALL NCCLOS(NCID,IERR)

IF(LWIND2D)THEN

!* wind speed u
  CNAME='Wind_E'
  CALL RDFVAR(CFORCU,CNAME,UFI)
  CNAME='Wind_N'
  CALL RDFVAR(CFORCV,CNAME,VFI)
ELSE

!* total wind speed
  CNAME='Wind'
  CALL RDFVAR(CFORCU,CNAME,UFI)
  VFI=0.0_JPRB
ENDIF

!* interpolate wind to correct height

IF(ZUV.NE.RALT)THEN
  DO JL=1,NPOI
    ZFAC=LOG(RALT/VFZ0F(JL))/LOG(ZUV/VFZ0F(JL))
    UFI(JL,1:NSTPFC)=ZFAC*UFI(JL,1:NSTPFC)
    VFI(JL,1:NSTPFC)=ZFAC*VFI(JL,1:NSTPFC)
  ENDDO
  WRITE(NULOUT,*)'SUFCDF: WIND DATA INTERPOLATED FROM ',ZUV,&
     &     ' TO ',RALT,' M'
  WRITE(NULOUT,*)'We are not sure if this is correct! '
  WRITE(NULOUT,*)'Check sufcdf'
!   CALL ABORT()
ENDIF

!* temperature
CNAME='Tair'
CALL RDFVAR(CFORCT,CNAME,TFI)

!* specific humidity
CNAME='Qair'
CALL RDFVAR(CFORCQ,CNAME,QFI)

!* surface pressure
CNAME='PSurf'
CALL RDFVAR(CFORCP,CNAME,PSFI)

!* ADIABATIC HEIGHT CORRECTION

IF(LOADIAB)THEN
! read surface geopotential        
  NCID = NCOPN(CFORCG, NCNOWRIT, IERR)
  ISTART2=1
  ICOUNT2(1)=NILON
  ICOUNT2(2)=NILAT
  NHORI=NILON*NILAT
  ALLOCATE (ZREAL3(NHORI,1))
  ALLOCATE (ZREAL3D(NLALO,1))
  ALLOCATE (ZSLMI(NHORI))
  ZSLMI=1.
  ALLOCATE (ZLATI(NILAT))
  ALLOCATE (ZLONI(NILON))
  NVARID = NCVID(NCID, 'lat', IERR)
  CALL NCVGT(NCID, NVARID, 1, NILAT, ZLATI, IERR)
  NVARID = NCVID(NCID, 'lon', IERR)
  CALL NCVGT(NCID, NVARID, 1, NILON, ZLONI, IERR)

  NVARID = NCVID(NCID, 'geopot', IERR)
  CALL NCVGT(NCID, NVARID, ISTART2,ICOUNT2, ZREAL3(1,1), IERR)
  CALL NCCLOS(NCID,IERR)
  IF(LOINTP)THEN
    !CALL INTPF(NILON,NILAT,NLALO,ZLONI,ZLATI,&
    ! &               ZREAL3(1,1),ZSLMI,ZREAL3D(1,1))
    WRITE(NULOUT,*)'LOINTP option not possivle in sufcdf'
    CALL ABORT
  ELSE
    ZREAL3D(:,1)=ZREAL3(1,1)
  ENDIF
  CALL MINMAX('GEOPOT',ZREAL3D(:,1),NMX,NMY,LMASK,NULOUT)
  ALLOCATE (ZGEOPD(NPOI))
  ZGEOPD=PACK(ZREAL3D(:,1),LMASK)
  DO JL=1,NPOI
    ZDZ=(VFGEO(JL)-ZGEOPD(JL))/RG
    DO JT=1,NSTPFC
      ZQS=FOEEW(TFI(JL,JT))/PSFI(JL,JT)
      ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQS)
      ZQS=ZQS*ZCOR
      ZRH=MIN(1._JPRB,QFI(JL,JT)/ZQS)
      TFI(JL,JT)=TFI(JL,JT)-0.0065_JPRB*ZDZ
      PSFI(JL,JT)=PSFI(JL,JT)-10.0_JPRB*ZDZ
      ZQS=FOEEW(TFI(JL,JT))/PSFI(JL,JT)
      ZCOR=1.0_JPRB/(1.0_JPRB-RETV*ZQS)
      ZQS=ZQS*ZCOR
      QFI(JL,JT)=ZRH*ZQS
    ENDDO
  ENDDO
  DEALLOCATE(ZGEOPD,ZREAL3,ZREAL3D,ZSLMI,ZLONI,ZLATI)
ENDIF
   
!* shortwave radiation
CNAME='SWdown'
CALL RDFVAR(CFORCSW,CNAME,SRFFI)

!* longwave radiation
CNAME='LWdown'
CALL RDFVAR(CFORCLW,CNAME,TRFFI)

!* rainfall (all large scale)
CNAME='Rainf'
CALL RDFVAR(CFORCRAIN,CNAME,R30FI)

!* snowfall (all large scale)
CNAME='Snowf'
CALL RDFVAR(CFORCSNOW,CNAME,S30FI)

LCRAINF=.FALSE.
LCSNOWF=.FALSE.
IF (LCRAINF) THEN
!* rainfall (convective scale)
  CNAME='CRainf'
  CALL RDFVAR(CFORCRAIN,CNAME,R30FI_C)
  R30FI(:,1:NSTPFC)=R30FI(:,1:NSTPFC)-R30FI_C(:,1:NSTPFC)
  IF (MINVAL(R30FI).LT.0.0_JPRB) THEN
    WRITE(NULOUT,*) " CONVECTIVE RAIN FLUX NEGATIVE, ABORT! "
    CALL ABORT
  ENDIF
ELSE
  R30FI_C(:,1:NSTPFC)=0.0_JPRB
ENDIF

IF (LCSNOWF) THEN
!* snowfall (convective scale)
  CNAME='CSnowf'
  CALL RDFVAR(CFORCSNOW,CNAME,S30FI_C)
  S30FI(:,1:NSTPFC)=S30FI(:,1:NSTPFC)-S30FI_C(:,1:NSTPFC)
  IF (MINVAL(S30FI).LT.0.0_JPRB) THEN
    WRITE(NULOUT,*) " CONVECTIVE SNOW FLUX NEGATIVE, ABORT! "
    CALL ABORT
  ENDIF
ELSE
  WRITE(NULOUT,*) " CONVECTIVE SNOW FLUX NOT PRESENT, SET TO 0. "
  S30FI_C(:,1:NSTPFC)=0.0_JPRB
ENDIF

WRITE(NULOUT,*) " FORCING DATA READ FOR ",NSTPFC," FORCING STEPS"

RETURN
END SUBROUTINE SUFCDF
