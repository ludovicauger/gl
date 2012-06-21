SUBROUTINE SUFPD


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,&
            &NDLSUR   ,NDGUX    ,NDLUX
USE YEMDIM   , ONLY : NBZONG   ,NBZONL
USE YOMFPC   , ONLY : CFPFMT   ,CFPDOM   ,NFPDOM   ,LTRACEFP ,LFPSPEC
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,&
            &RLONW    ,RLONE    ,NFPLUX   ,NFPGUX
USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,&
            &ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,&
            &ELAT2    ,ELON0    ,ELAT0    ,EBETA    ,RCORI_ACAD ,&
            &LMAP
USE YOMCT0   , ONLY : LFPART2  ,LELAM
USE YOMCST   , ONLY : RPI      ,RA
USE YOMARG   , ONLY : NARGS    ,UGEMU    ,UBETA    ,USTRET

#ifdef DOC

!**** *SUFPD*  - INITIALIZE FULL-POS HORIZONTAL SUBDOMAINS

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMFPD AND CHECKS IT.
!        COMPUTES TOTAL NUMBER OF OUTPUT POINTS.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPD*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMLUN
!        PARDIM
!        PARFPOS
!        YOMFPD
!        NAMFPD

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        MODIFIED : 95-12-15 by P. Le Moigne: Aladin case included.
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-31-10 R. El Khatib (Modify default values)
!        Modified : 98-06-09 R. El Khatib (Set default latlon domain inside
!                   aladin small enough to remain 2 rows within the model area
!                   in order not to degenerate horizontal interpolations.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - remove obsolete comments about poles.
!         - remove poles from NFPD1 calculation for spherical geometry output.
!        Modified : 98-07-07  R. El Khatib (Move computation of NFPD1 to SUFPG)
!        Modified : 98-10-01  R. El Khatib (Move computation of NFPSIZEG to SUFPG1)
!        Modified : 98-10-01  R. El Khatib (Remove NFPGP)
!        Modified : 98-11-27 P. Le Moigne (bug correction)
!        Modified : 99-01-14  R. El Khatib (Remove tests out of object)
!        Modified : 01-03-26  R. El Khatib (More controls + modified default values for aladin)
!        Modified : 01-05-25  J. Masek (RCORI_ACAD added to NEMGEO/YEMGEO)
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

CHARACTER*39 CL
REAL_B, ALLOCATABLE :: ZGGM(:,:), ZZGNY(:,:), ZZGNX(:,:)
REAL_B, ALLOCATABLE :: ZZGLAM(:,:), ZZGLAT(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IGIV0, IROTEQ, ISOTRP, J, JI

!     LOCAL REAL SCALARS
REAL_B :: ELX, ELY, ZBETA, ZDELX, ZDELY, ZEPS, ZLAMAX,&
          &ZLAMIN, ZLAT0, ZLAT1, ZLAT2, ZLATR, ZLOMAX, &
          &ZLOMIN, ZLON0, ZLON1, ZLON2, ZLONR, ZRPK

#include "namfpd.h"
#include "nemgeo.h"

!     ------------------------------------------------------------------

ZEPS=EPSILON(_ONE_)*100._JPRB

!*       1. SET DEFAULT VALUES
!           -------------------

IF (.NOT.LELAM.AND.(CFPFMT == 'GAUSS'.OR.CFPFMT == 'MODEL')) THEN
!       Default values as the global model
  NLAT(1)=NDGL
  NLON(1)=NDLON
  RLATN(1)=90._JPRB
  RLATS(1)=-90._JPRB
  RLONW(1)=0._JPRB
  RLONE(1)=360._JPRB
  NFPLUX=0
  NFPGUX=0
ELSEIF (LELAM.AND.(CFPFMT == 'LELAM'.OR.CFPFMT == 'MODEL')) THEN
!       Read namelist or command line, waiting for a cleanup
  CALL POSNAM(NULNAM,'NEMGEO')
  READ(NULNAM,NEMGEO)
  IF (NARGS /= 0.OR.LFPART2) THEN
    ELAT1=MOD(UGEMU(5)*180._JPRB/RPI,360._JPRB)
    ELON1=MOD(UGEMU(4)*180._JPRB/RPI,360._JPRB)
    ELAT2=MOD(UGEMU(7)*180._JPRB/RPI,360._JPRB)
    ELON2=MOD(UGEMU(6)*180._JPRB/RPI,360._JPRB)
  ENDIF
!       Default values as the LAM model
  NFPLUX=NDLUX
  NFPGUX=NDGUX
  IF (CFPFMT == 'MODEL'.OR.LFPSPEC) THEN
    NLON(1)=NDLON
    NLAT(1)=NDGL
  ELSE
    NLON(1)=NDLUX
    NLAT(1)=NDGUX
  ENDIF
  RLATS(1)=ELAT1
  IF (RLATS(1) > 180._JPRB+ZEPS) THEN
    RLATS(1)=RLATS(1)-360._JPRB
  ENDIF
  RLATN(1)=ELAT2
  IF (RLATN(1) > 180._JPRB+ZEPS) THEN
    RLATN(1)=RLATN(1)-360._JPRB
  ENDIF
  RLONW(1)=ELON1
  IF (RLONW(1) > 180._JPRB+ZEPS) THEN
    RLONW(1)=RLONW(1)-360._JPRB
  ENDIF
  RLONE(1)=ELON2
  IF (RLONE(1) > 180._JPRB+ZEPS) THEN
    RLONE(1)=RLONE(1)-360._JPRB
  ENDIF
ELSEIF (.NOT.LELAM.AND.CFPFMT == 'LELAM') THEN
  IF     (CFPDOM(1) == 'BELG') THEN
    RLATN(1)=53.62576250095276_JPRB
    RLATS(1)=47.00552234610564_JPRB
    RLONW(1)=359.7271331650663_JPRB
    RLONE(1)=10.81654377459938_JPRB
    NFPLUX=61
    NFPGUX=61
  ELSEIF (CFPDOM(1) == 'SLOV') THEN
    RLATN(1)=50.31862495_JPRB
    RLATS(1)=41.48230800_JPRB
    RLONW(1)=8.11809117_JPRB
    RLONE(1)=19.87921810_JPRB
    NFPLUX=37
    NFPGUX=37
  ELSEIF (CFPDOM(1) == 'MARO') THEN
    RLATN(1)=43.03274783_JPRB
    RLATS(1)=18.41928424_JPRB
    RLONW(1)=-19.89127081_JPRB
    RLONE(1)=9.83167877_JPRB
    NFPLUX=149
    NFPGUX=149
  ELSEIF (CFPDOM(1) == 'OPMA') THEN
    RLATN(1)=43.84932233_JPRB
    RLATS(1)=17.32436063_JPRB
    RLONW(1)=-20.79065513_JPRB
    RLONE(1)=11.39205009_JPRB
    NFPLUX=97
    NFPGUX=97
  ELSEIF (CFPDOM(1) == 'LACE') THEN
    RLATN(1)=56.04274264_JPRB
    RLATS(1)=33.07606553_JPRB
    RLONW(1)=1.16026046_JPRB
    RLONE(1)=41.19323585_JPRB
    NFPGUX=181
    NFPLUX=205
  ELSEIF (CFPDOM(1) == 'ROUM') THEN
    RLATN(1)=52.86547894_JPRB
    RLATS(1)=35.28895004_JPRB
    RLONW(1)=14.16917554_JPRB
    RLONE(1)=39.71861793_JPRB
    NFPLUX=61
    NFPGUX=61
  ELSEIF (CFPDOM(1) == 'FRAN') THEN
    RLATN(1)=54.97543335_JPRB
    RLATS(1)=33.66090012_JPRB
    RLONW(1)=-11.17915630_JPRB
    RLONE(1)=19.64583206_JPRB
    NFPLUX=189
    NFPGUX=189
  ELSE
!   Old domain ALADIN-FRANCE
    RLATN(1)=55.02332687_JPRB
    RLATS(1)=36.20003128_JPRB
    RLONW(1)=-9.18826294_JPRB
    RLONE(1)=19.26073265_JPRB
    NFPLUX=169
    NFPGUX=169
  ENDIF
  IF (LFPSPEC) THEN
    NLON(1)=NFPLUX+11
    NLAT(1)=NFPGUX+11
  ELSE
    NLON(1)=NFPLUX
    NLAT(1)=NFPGUX
  ENDIF
ELSEIF (LELAM.AND.CFPFMT == 'GAUSS') THEN
  NLAT(1)=32
  NLON(1)=64
  RLATN(1)=90._JPRB
  RLATS(1)=-90._JPRB
  RLONW(1)=0._JPRB
  RLONE(1)=360._JPRB
  NFPLUX=0
  NFPGUX=0
ELSE
  DO J=1, NFPDOM
    IF     (CFPDOM(J) == 'HENORD') THEN
      NLAT(J)=60
      NLON(J)=180
      RLATN(J)=89.25_JPRB
      RLATS(J)=0.75_JPRB
      RLONW(J)=_ZERO_
      RLONE(J)=358._JPRB
    ELSEIF (CFPDOM(J) == 'HESUDC') THEN
      NLAT(J)=60
      NLON(J)=180
      RLATN(J)=-0.75_JPRB
      RLATS(J)=-89.25_JPRB
      RLONW(J)=_ZERO_
      RLONE(J)=358._JPRB
    ELSEIF (CFPDOM(J) == 'HESUDA') THEN
      NLAT(J)=30
      NLON(J)=90
      RLATN(J)=-1.5_JPRB
      RLATS(J)=-88.5_JPRB
      RLONW(J)=_ZERO_
      RLONE(J)=356._JPRB
    ELSEIF (CFPDOM(J) == 'ATLMED') THEN
      NLAT(J)=65
      NLON(J)=129
      RLATN(J)=72.75_JPRB
      RLATS(J)=24.75_JPRB
      RLONW(J)=-84._JPRB
      RLONE(J)=44._JPRB
    ELSEIF (CFPDOM(J) == 'EURATL') THEN
      NLAT(J)=103
      NLON(J)=103
      RLATN(J)=71.25_JPRB
      RLATS(J)=20.25_JPRB
      RLONW(J)=-32._JPRB
      RLONE(J)=36._JPRB
    ELSEIF (CFPDOM(J) == 'ZONCOT') THEN
      NLAT(J)=81
      NLON(J)=81
      RLATN(J)=63.75_JPRB
      RLATS(J)=33.75_JPRB
      RLONW(J)=-20._JPRB
      RLONE(J)=20._JPRB
    ELSEIF (CFPDOM(J) == 'FRANCE') THEN
      NLAT(J)=61
      NLON(J)=61
      RLATN(J)=53.25_JPRB
      RLATS(J)=38.25_JPRB
      RLONW(J)=-8._JPRB
      RLONE(J)=12._JPRB
    ELSEIF (CFPDOM(J) == 'GLOB15') THEN
      NLAT(J)=121
      NLON(J)=240
      RLATN(J)=90._JPRB
      RLATS(J)=-90._JPRB
      RLONW(J)=_ZERO_
      RLONE(J)=358.5_JPRB
    ELSEIF (CFPDOM(J) == 'EURAT5') THEN
      NLAT(J)=105
      NLON(J)=149
      RLATN(J)=72._JPRB
      RLATS(J)=20._JPRB
      RLONW(J)=-32._JPRB
      RLONE(J)=42._JPRB
    ELSEIF (CFPDOM(J) == 'ATOUR10') THEN
      NLAT(J)=81
      NLON(J)=166
      RLATN(J)=80._JPRB
      RLATS(J)=_ZERO_
      RLONW(J)=-100._JPRB
      RLONE(J)=65._JPRB
    ELSEIF (CFPDOM(J) == 'EUROC25') THEN
      NLAT(J)=105
      NLON(J)=129
      RLATN(J)=61._JPRB
      RLATS(J)=35._JPRB
      RLONW(J)=-15._JPRB
      RLONE(J)=17._JPRB
    ELSEIF (CFPDOM(J) == 'GLOB25') THEN
      NLAT(J)=73
      NLON(J)=144
      RLATN(J)=90._JPRB
      RLATS(J)=-90._JPRB
      RLONW(J)=_ZERO_
      RLONE(J)=357.5_JPRB
    ELSEIF (CFPDOM(J) == 'EURSUD') THEN
      NLAT(J)=41
      NLON(J)=54
      RLATN(J)=48.25_JPRB
      RLATS(J)=28.25_JPRB
      RLONW(J)=-34._JPRB/3._JPRB
      RLONE(J)=24._JPRB
    ELSEIF (CFPDOM(J) == 'EUREST') THEN
      NLAT(J)=39
      NLON(J)=73
      RLATN(J)=60.25_JPRB
      RLATS(J)=41.25_JPRB
      RLONW(J)=-56._JPRB/3._JPRB
      RLONE(J)=88._JPRB/3._JPRB
    ELSEIF (CFPDOM(J) == 'GRID25') THEN
      NLAT(J)=21
      NLON(J)=41
      RLATN(J)=75._JPRB
      RLATS(J)=25._JPRB
      RLONW(J)=-50._JPRB
      RLONE(J)=50._JPRB
    ELSEIF (CFPDOM(J) == 'MAROC') THEN
      NLAT(J)=158
      NLON(J)=171
      RLATN(J)=42.90_JPRB
      RLATS(J)=19.20_JPRB
      RLONW(J)=-19.80_JPRB
      RLONE(J)=5.85_JPRB
    ELSEIF (CFPDOM(J) == 'OCINDIEN15') THEN
      NLAT(J)=67
      NLON(J)=89
      RLATN(J)=33._JPRB
      RLATS(J)=-66._JPRB
      RLONW(J)=_ZERO_
      RLONE(J)=132._JPRB
    ELSEIF (CFPDOM(J) == 'REUNION05') THEN
      NLAT(J)=61
      NLON(J)=141
      RLATN(J)=-5._JPRB
      RLATS(J)=-35._JPRB
      RLONW(J)=30._JPRB
      RLONE(J)=100._JPRB
    ELSE
      IF (LELAM) THEN
        NLON(J)=NDLUX
        NLAT(J)=NDGUX
!       Find largest LALON domain included
        IF (NARGS /= 0.OR.LFPART2) THEN
          IROTEQ=INT(UGEMU(1))
          ZLONR=UGEMU(2)
          ZLATR=UGEMU(3)
          ZBETA=UBETA
          ZLON1=UGEMU(4)
          ZLAT1=UGEMU(5)
          ZLON2=UGEMU(6)
          ZLAT2=UGEMU(7)
          ZLON0=UGEMU(8)
          ZLAT0=UGEMU(9)
          ZRPK=UGEMU(10)
          ISOTRP=INT(UGEMU(11))
          IGIV0=INT(UGEMU(12))
        ELSE
          NROTEQ= 0
          NSOTRP= 0
          NGIV0 = 0
          ERPK  = 1._JPRB
          ELONR = 0._JPRB
          ELATR = 0._JPRB
          EBETA = 0._JPRB
          ELON1 =-10.32313683_JPRB
          ELAT1 = 24.28385931_JPRB
          ELON2 = 44.06090882_JPRB
          ELAT2 = 59.28475399_JPRB
          ELON0 = 10._JPRB
          ELAT0 = 60._JPRB
          CALL POSNAM(NULNAM,'NEMGEO')
          READ(NULNAM,NEMGEO)
          IROTEQ=NROTEQ
          ISOTRP=NSOTRP
          IGIV0 =NGIV0
          ZRPK  =ERPK
          ZLONR =ELONR*RPI/180._JPRB
          ZLATR =ELATR*RPI/180._JPRB
          ZBETA =EBETA*RPI/180._JPRB
          ZLON1 =ELON1*RPI/180._JPRB
          ZLAT1 =ELAT1*RPI/180._JPRB
          ZLON2 =ELON2*RPI/180._JPRB
          ZLAT2 =ELAT2*RPI/180._JPRB
          ZLON0 =ELON0*RPI/180._JPRB
          ZLAT0 =ELAT0*RPI/180._JPRB
        ENDIF
        ALLOCATE(ZGGM  (0:NDLSUR,NDGSA:NDGEN))
        ALLOCATE(ZZGNX (0:NDLSUR,NDGSA:NDGEN))
        ALLOCATE(ZZGNY (0:NDLSUR,NDGSA:NDGEN))
        ALLOCATE(ZZGLAM(0:NDLSUR,NDGSA:NDGEN))
        ALLOCATE(ZZGLAT(0:NDLSUR,NDGSA:NDGEN))
        CALL EGGX(RPI,RA,IROTEQ,ZLONR,ZLATR,ZBETA,ZLON1,ZLAT1,&
         &ZLON2,ZLAT2,ZLON0,ZLAT0,ZRPK,NULOUT,ISOTRP,&
         &IGIV0,ZZGLAM,ZZGLAT,ZGGM,ZZGNX,ZZGNY,0,NDLSUR,&
         &NDGSA,NDGEN,1,NDLUX,1,NDGUX,ZDELX,ZDELY)
        ZLAMAX= ZZGLAT(2,NDGUX-1)
        ZLAMIN= ZZGLAT(2,2)
        ZLOMAX= ZZGLAM(NDLUX-1,2)
        ZLOMIN= ZZGLAM(2,2)
        DO JI=2,NDLUX-1
          ZLAMAX=MIN(ZZGLAT(JI,NDGUX-1),ZLAMAX)
          ZLAMIN=MAX(ZZGLAT(JI,2),ZLAMIN)
        ENDDO
        DO JI=2,NDGUX-1
          ZLOMAX=MIN(ZZGLAM(NDLUX-1,JI),ZLOMAX)
          ZLOMIN=MAX(ZZGLAM(2,JI),ZLOMIN)
        ENDDO
        RLATN(J)=(ZLAMAX*180._JPRB/RPI)-0.01_JPRB
        RLATS(J)=(ZLAMIN*180._JPRB/RPI)+0.01_JPRB
        RLONW(J)=(ZLOMIN*180._JPRB/RPI)+0.01_JPRB
        RLONE(J)=(ZLOMAX*180._JPRB/RPI)-0.01_JPRB
        IF (RLONE(J) < RLONW(J)) THEN
          RLONW(J)=RLONW(J)-360._JPRB
        ENDIF
        DEALLOCATE(ZGGM)
        DEALLOCATE(ZZGNX)
        DEALLOCATE(ZZGNY)
        DEALLOCATE(ZZGLAM)
        DEALLOCATE(ZZGLAT)
      ELSE
        NLAT(J)=0
        NLON(J)=0
        RLATN(J)=_ZERO_
        RLATS(J)=_ZERO_
        RLONW(J)=_ZERO_
        RLONE(J)=_ZERO_
      ENDIF
    ENDIF
  ENDDO
  NFPLUX=0
  NFPGUX=0
ENDIF


!*       2. READ NAMELIST
!           -------------

IF (CFPFMT /= 'MODEL') THEN
  CALL POSNAM(NULNAM,'NAMFPD')
  READ(NULNAM,NAMFPD)
  IF (CFPFMT /= 'LELAM') THEN
    NFPLUX=0
    NFPGUX=0
  ENDIF
ENDIF

!*       3. CHECK VALUES
!           ------------

IERR=0
CL=' '
DO J=1, NFPDOM
  IF ((RLATN(J) < (-90._JPRB-ZEPS)).OR.(RLATN(J) > (90._JPRB+ZEPS))) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' RLATN('',I2,'') = '',F6.1,&
     &'' OUT OF [-90.,90.]'')') J, RLATN(J)
    WRITE(NULERR,*) CL
  ENDIF
  IF ((RLATS(J) < (-90._JPRB-ZEPS)).OR.(RLATS(J) > (90._JPRB+ZEPS))) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' RLATS('',I2,'') = '',F6.1,&
     &'' OUT OF [-90.,90.]'')') J, RLATS(J)
    WRITE(NULERR,*) CL
  ENDIF
  IF ((RLONW(J) < (-360._JPRB-ZEPS)).OR.(RLONW(J) > (360._JPRB+ZEPS)))THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' RLONW('',I2,'') = '',F6.1,&
     &'' OUT OF [-360.,360.]'')') J, RLONW(J)
    WRITE(NULERR,*) CL
  ENDIF
  IF ((RLONE(J) < (-360._JPRB-ZEPS)).OR.(RLONE(J) > (360._JPRB+ZEPS)))THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' RLONE('',I2,'') = '',F6.1,&
     &'' OUT OF [-360.,360.]'')') J, RLONE(J)
    WRITE(NULERR,*) CL
  ENDIF
ENDDO

CL=' '
DO J=1, NFPDOM
  IF (NLAT(J) < 1) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' NLAT('',I2,'') = '',I5,&
     &'' LESS THAN 1 !!!'')') J,NLAT(J)
    WRITE(NULERR,*) CL
  ENDIF
  IF (NLON(J) < 1) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' NLON('',I2,'') = '',I5,&
     &'' LESS THAN 1 !!!'')') J,NLON(J)
    WRITE(NULERR,*) CL
  ENDIF
ENDDO

CL=' '
IF (CFPFMT == 'LELAM') THEN
  DO J=1, NFPDOM
    IF (NFPGUX > NLAT(J)) THEN
      IERR=IERR+1
      WRITE(UNIT=CL,FMT='(''ERROR : NFPGUX > NLAT('',I2,'')'')') J
      WRITE(NULERR,*) CL
    ENDIF
    IF (NFPLUX > NLON(J)) THEN
      IERR=IERR+1
      WRITE(UNIT=CL,FMT='(''ERROR : NFPLUX > NLON('',I2,'')'')') J
      WRITE(NULERR,*) CL
    ENDIF
  ENDDO
ENDIF

!*       4. PRINT OUT FINAL VALUES
!           ----------------------


IF(LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPD'')')
  IF (NFPDOM > 0) THEN
    WRITE(UNIT=NULOUT,FMT=&
     &'('' (J CFPDOM NLAT NLON RLATN RLATS RLONW RLONE)'')')
    WRITE(UNIT=NULOUT,FMT='(2('' ('',I2,1X,A7,2I5,4F8.2,'')''))')&
     &(J,CFPDOM(J),NLAT(J),NLON(J),RLATN(J),RLATS(J),RLONW(J),&
     &RLONE(J),J=1,NFPDOM)
    WRITE(UNIT=NULOUT,FMT='(&
     &'' NFPLUX = '',I4,'' NFPGUX = '',I4)') NFPLUX,NFPGUX
  ENDIF
ENDIF

IF (IERR > 0) CALL ABOR1('SUFPD: ABOR1 CALLED')

RETURN
END SUBROUTINE SUFPD
