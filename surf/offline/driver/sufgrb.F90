SUBROUTINE SUFGRB

USE YOMFORC1S, ONLY : JPSTPFC  ,UFI      ,VFI      ,TFI      ,&
     &            QFI      ,PSFI     ,SRFFI    ,TRFFI    ,R30FI    ,&
     &            S30FI    ,R30FI_C  ,S30FI_C  ,DTIMFC   ,RTSTFC   ,&
     &            NSTPFC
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
!        GIANPAOLO BALSAMO  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-03-13
!        JEAN-FRANCOIS MAHFOUF AND PEDRO VITERBO *ECMWF*
!        BART VD HURK (KNMI): READING NETCDF INPUT

#endif
IMPLICIT NONE
CHARACTER CHEADER*400
CHARACTER*100 CNAME

!* interface
!
INTEGER ISTART3(3),ICOUNT3(3),IDUMAR(10)
INTEGER ISTART2(2),ICOUNT2(2)
INTEGER NCID,IERR,NIDLON,NILON,NIDLAT,NILAT,NIDTIM,NITIM,NVARID,IDUM,&
     &       NVARS,NDIM,NGATTS,IRECDIM

!* Other variables
INTEGER(KIND=JPIM) :: IFHR,IFMIN,IFSS,IDATST,ISTHR,ISTMIN,ISTSS,&
     &       ITIMST,IRDST,JT,NMX,NMY,NHORI,IVAR,JL
REAL(KIND=JPRB) :: ZFORREF,ZFORST,ZFORLS,ZTSTRT,ZTIMEN,ZFCEN,&
     &       ZFAC,ZDZ,ZQS,ZCOR,ZRH
LOGICAL ::      LOINTP	! spatial interpolation (only when forcing = 2D)

#include "fcttim.h"
#include "namforc1s.h"
#include "fcttre.h"

!---------------------------------------------------------------------
! CONTENTS OF ERA-40 FILE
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
ZDTFORC=3600.
ZUV=10.0_JPRB
IFYYYY=1979
IFMM=1
IFDD=1
IFTIM=0
ISTYYYY=0
ISTMM=0
ISTDD=0
ISTTIM=0
INSTFC=0
NDIMFORC=NDIMCDF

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

DTIMFC=ZDTFORC
IF(NDIMFORC.EQ.2)THEN
  LOINTP=.TRUE.
  LOINTP=.FALSE.
ELSE
  LOINTP=.FALSE.
ENDIF
WRITE(NULOUT,*)'ZPHISTA = ',ZPHISTA
WRITE(NULOUT,*)'DTIMFC  = ',DTIMFC

RALT = ZPHISTA
RZUV = ZUV

!* read forcing variables one by one
!* 2D wind , Convective Rain & Snow

!* wind speed u
CNAME='Wind_E'
CALL RDFVARGRB(CFORCU,CNAME,UFI)

!* wind speed v
CNAME='Wind_N'
CALL RDFVARGRB(CFORCV,CNAME,VFI)

!* interpolate wind to correct height

IF(ZUV.NE.RALT)THEN
  DO JL=1,NPOI
    ZFAC=LOG(RALT/VFZ0F(JL))/LOG(ZUV/VFZ0F(JL))
    UFI(JL,1:NSTPFC)=ZFAC*UFI(JL,1:NSTPFC)
    VFI(JL,1:NSTPFC)=ZFAC*VFI(JL,1:NSTPFC)
  ENDDO
  WRITE(NULOUT,*)'SUFCDF: WIND DATA INTERPOLATED FROM ',ZUV,&
     &     ' TO ',RALT,' M'
ENDIF

TFI=0.0
QFI=0.0
PSFI=0.0
SRFFI=0.0
TRFFI=0.0
R30FI=0.0
S30FI=0.0
R30FI_C=0.0
S30FI_C=0.0


!* temperature
CNAME='Tair'
CALL RDFVARGRB(CFORCT,CNAME,TFI)

!* specific humidity
CNAME='Qair'
CALL RDFVARGRB(CFORCQ,CNAME,QFI)

!* surface pressure
CNAME='PSurf'
CALL RDFVARGRB(CFORCP,CNAME,PSFI)

!* shortwave radiation
CNAME='SWdown'
CALL RDFVARGRB(CFORCSW,CNAME,SRFFI)

!* longwave radiation
CNAME='LWdown'
CALL RDFVARGRB(CFORCLW,CNAME,TRFFI)

!* rainfall (large scale)
CNAME='Rainf'
CALL RDFVARGRB(CFORCRAIN,CNAME,R30FI)

!* snowfall (large scale)
CNAME='Snowf'
CALL RDFVARGRB(CFORCSNOW,CNAME,S30FI)

!* rainfall (convective scale)
!CNAME='CRainf'
!CALL RDFVARGRB(CFORCRAIN,CNAME,R30FI_C)

!* snowfall (convective scale)
!CNAME='CSnowf'
!CALL RDFVARGRB(CFORCSNOW,CNAME,S30FI_C)


WRITE(NULOUT,*) " FORCING DATA READ FOR ",NSTPFC," FORCING STEPS"

RETURN
END SUBROUTINE SUFGRB
