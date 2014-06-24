SUBROUTINE SUFPD

!**** *SUFPD*  - INITIALIZE FULL-POS HORIZONTAL SUBDOMAINS

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMFPD AND CHECKS IT.
!        COMPUTES TOTAL NUMBER OF OUTPUT POINTS.
!        Computes YOMFPD variables.

!        Important remark for angles (longitudes, latitudes):
!        - input angles of YEMGEO are in radians (ELON.., ELAT..)
!        - angles of YOMFPD are in degrees (RLON.., RLAT..)
!        - local variables appended by _DG are in degrees.
!        - local variables appended by _RD are in radians.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPD*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS
!        --------------------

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
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      Modified : 01-03-26  R. El Khatib (More controls + modified default values for aladin)
!      Modified : 01-04-13  M. Janousek (New domain definition)
!      Modified : 01-05-25  J. Masek (RCORI_ACAD added to NEMGEO/YEMGEO)
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 04-07-08 S. Martinez (Introduce ATOUR05 domain)
!      J-D Gril : 04-11-29  calls modif. for Mercator Rotated/tilted
!      Modified : 05-11-09 S. Martinez (Introduce ATOURX05 domain)
!      J-D Gril : 06-01-31 Initialization at 0,0 of ELAT0,ELON0 for latlon cases
!      Modified : 09-11-16 S. Martinez (Introduce EURAT01 domain)
!      J-D Gril : 06-01-31 Initialization at 0,0 of ELAT0,ELON0 for latlon cases
!      R. El Khatib : 24-Aug-2009 preinitialisations for safety
!      Modified : 09-11-16 S. Martinez (Introduce EURAT01 domain)
!      K. Yessad (Jan 2010): externalisation of group EGGX in XRD/IFSAUX
!      K. Yessad (oct 2010): compute RFPMS, multi-linear interpolations.
!      D. Degrauwe (feb 2012): boyd periodization
!      D. Degrauwe  : Feb 2012 alternative extension zone (E')
!      R. El Khatib : 01-Mar-2012 LFPSPEC => NFPOS
!      R. El Khatib : 27-Jul-2012 More prints
!      R. El Khatib : 05-Sep-2012 Cleanings
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE YOMDIM   , ONLY : YRDIM
USE YOMFPC   , ONLY : CFPFMT   ,CFPDOM   ,NFPDOM   ,LTRACEFP, NFPBOYD  ,&
 & LAGGED_BIPER, LRAW_BIPER
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATC    ,RLONC    ,RDELX    ,RDELY    ,&
 & RFPMS    ,NFPLUX   ,NFPGUX   ,&
 & RLONW    ,RLONE    ,RLATS    ,RLATN    , &
 & NFPBWX, NFPBLX, NFPBUX, NFPBEX,&
 & NFPBWY, NFPBLY, NFPBUY, NFPBEY, RFPBSCAL,&
 & NFPNOEXTZG, NFPNOEXTZL, NFPBZONL, NFPBZONG
USE YEMGEO   , ONLY : YREGEO
USE YOMCT0   , ONLY : LELAM, LRPLANE, NFPOS
USE YOMCST   , ONLY : RPI      ,RA

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=132)            :: CL

INTEGER(KIND=JPIM)            :: IERR, J, JI, IROTEQ, ISOTRP, IGIVO

REAL(KIND=JPRB)               :: ZDELX, ZDELY, ZEPS, ZRPK, ZRD2DG, ZDG2RD, ZBETA
REAL(KIND=JPRB)               :: ZLONC_DG, ZLATC_DG, ZLON0_DG, ZLAT0_DG, ZLON1_DG, ZLAT1_DG, ZLON2_DG, ZLAT2_DG
REAL(KIND=JPRB)               :: ZLAMAX_RD, ZLAMIN_RD, ZLOMAX_RD, ZLOMIN_RD, ZLONR_RD, ZLATR_RD

REAL(KIND=JPRB) , ALLOCATABLE :: ZGLON_RD(:,:),ZGLAT_RD(:,:),ZNORX(:,:),ZNORY(:,:),ZGM(:,:)
REAL(KIND=JPRB)               :: ZHOOK_HANDLE
LOGICAL                       :: LLMRT

!     ------------------------------------------------------------------

#include "eggx_n.h"

#include "abor1.intfb.h"
#include "posnam.intfb.h"

#include "namfpd.nam.h"

!     ------------------------------------------------------------------
ASSOCIATE( &
 & NDGLG=>YRDIM%NDGLG, NDLUXG=>YRDIM%NDLUXG, NDGUNG=>YRDIM%NDGUNG, &
 & NDGUXG=>YRDIM%NDGUXG, NDLUNG=>YRDIM%NDLUNG, NDLON=>YRDIM%NDLON, &
 & EDELX=>YREGEO%EDELX, EDELY=>YREGEO%EDELY, ELONC=>YREGEO%ELONC, &
 & ELATC=>YREGEO%ELATC, ELON0=>YREGEO%ELON0, ELAT0=>YREGEO%ELAT0, &
 & LMRT=>YREGEO%LMRT, LREDEL_IN_METRES=>YREGEO%LREDEL_IN_METRES)
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPD',0,ZHOOK_HANDLE)

ZEPS=EPSILON(1.0_JPRB)*100._JPRB
ZRD2DG=180.0_JPRB/RPI
ZDG2RD=RPI/180.0_JPRB

!*       1. SET DEFAULT VALUES
!           -------------------

IF (.NOT.LELAM.AND.(CFPFMT == 'GAUSS'.OR.CFPFMT == 'MODEL')) THEN
  ! * Arrival grid and departure grid are Gaussian grids
  !   Default values as the global model
  !   (RDELX,RDELY) is given in degrees.
  NLAT(1)=NDGLG
  NLON(1)=NDLON
  RLONC(1)=0.0_JPRB
  RLATC(1)=0.0_JPRB
  RDELX(1)=180._JPRB/REAL(NDGLG,JPRB)
  RDELY(1)=360._JPRB/REAL(NDLON,JPRB)
  NFPLUX=0
  NFPGUX=0
ELSEIF (LELAM.AND.(CFPFMT == 'LELAM'.OR.CFPFMT == 'MODEL')) THEN
  ! * Arrival grid = LELAM grid
  !   (RDELX,RDELY) is given in metres, EDELX and EDELY are assumed to be in metres.
  NFPLUX=NDLUXG
  NFPGUX=NDGUXG
  IF (CFPFMT == 'MODEL'.OR.NFPOS > 1) THEN
    NLON(1)=NDLON
    NLAT(1)=NDGLG
  ELSE
    NLON(1)=NDLUXG
    NLAT(1)=NDGUXG
  ENDIF
  RLATC(1)=ELATC*ZRD2DG
  RLONC(1)=ELONC*ZRD2DG
  IF (RLONC(1) > 180._JPRB+ZEPS) THEN
    RLONC(1)=RLONC(1)-360._JPRB
  ENDIF
  IF (LREDEL_IN_METRES) THEN
    RDELX(1)=EDELX
    RDELY(1)=EDELY
  ELSE
    IF (NFPOS /= 0) THEN
      IERR=IERR+1
      WRITE(UNIT=CL,FMT='(''ERROR IN SUFPD: EDELX and EDELY are not in the right unit, expected metres'')')
      WRITE(NULERR,*) CL
    ENDIF
  ENDIF
ELSEIF (.NOT.LELAM.AND.CFPFMT == 'LELAM') THEN
  ! * Arrival grid = LELAM grid
  !   (RDELX,RDELY) is given in metres.
  IF     (CFPDOM(1) == 'BELG') THEN
    RLONC(1)= 4.90727841961041_JPRB
    RLATC(1)= 50.44595488554766_JPRB
    RDELX(1)= 12715.66669793552_JPRB
    RDELY(1)= 12715.66669793411_JPRB
    NFPLUX=61
    NFPGUX=61
  ELSEIF (CFPDOM(1) == 'SLOV') THEN
    RLONC(1)= 13.52668207859151_JPRB
    RLATC(1)= 46.05017943078632_JPRB
    RDELX(1)= 26271.55175829969_JPRB
    RDELY(1)= 26271.55175398597_JPRB
    NFPLUX=37
    NFPGUX=37
  ELSEIF (CFPDOM(1) == 'MARO') THEN
    RLONC(1)= -6.9999999966693_JPRB
    RLATC(1)= 31.56059436526966_JPRB
    RDELX(1)= 18808.17792427479_JPRB
    RDELY(1)= 18808.17793051683_JPRB
    NFPLUX=149
    NFPGUX=149
  ELSEIF (CFPDOM(1) == 'OPMA') THEN
    RLONC(1)= -7.00000000285346_JPRB
    RLATC(1)= 31.56059442218072_JPRB
    RDELX(1)= 31336.13988918715_JPRB
    RDELY(1)= 31336.13991686922_JPRB
    NFPLUX=97
    NFPGUX=97
  ELSEIF (CFPDOM(1) == 'LACE14') THEN
    RLONC(1)= 16.99999999944358_JPRB
    RLATC(1)= 46.24470063381371_JPRB
    RDELX(1)= 14734.913810093_JPRB
    RDELY(1)= 14734.91380550296_JPRB
    NFPGUX=181
    NFPLUX=205
  ELSEIF (CFPDOM(1) == 'LACE12') THEN
    RLONC(1)=17._JPRB
    RLATC(1)=46.2447006_JPRB
    RDELX(1)=12176.15632814141_JPRB
    RDELY(1)=12176.15632814142_JPRB
    NFPGUX=205
    NFPLUX=229
  ELSEIF (CFPDOM(1) == 'LACE20') THEN
    RLONC(1)=17.00000000009107_JPRB
    RLATC(1)=46.24470062058892_JPRB
    RDELX(1)=20678.82820101414_JPRB
    RDELY(1)=20678.82820101414_JPRB
    NFPLUX=139
    NFPGUX=124
  ELSEIF (CFPDOM(1) == 'ROUM') THEN
    RLONC(1)= 25.00000000483406_JPRB
    RLATC(1)= 44.77301981937139_JPRB
    RDELX(1)= 33102.62857952392_JPRB
    RDELY(1)= 33102.6285617361_JPRB
    NFPLUX=61
    NFPGUX=61
  ELSEIF (CFPDOM(1) == 'FRAN') THEN
    RLONC(1)= 1.27754303826285_JPRB
    RLATC(1)= 45.31788242335041_JPRB
    RDELX(1)= 12715.66779231173_JPRB
    RDELY(1)= 12715.67301977791_JPRB
    NFPLUX=189
    NFPGUX=189
  ELSE
    ! Old domain ALADIN-FRANCE
    RLONC(1)= 2.57831063089259_JPRB
    RLATC(1)= 46.46884540633992_JPRB
    RDELX(1)= 12715.66736292664_JPRB
    RDELY(1)= 12715.6635946432_JPRB
    NFPLUX=169
    NFPGUX=169
  ENDIF
  IF (NFPOS > 1) THEN
    NLON(1)=NFPLUX+11
    NLAT(1)=NFPGUX+11
  ELSE
    NLON(1)=NFPLUX
    NLAT(1)=NFPGUX
  ENDIF
ELSEIF (LELAM.AND.CFPFMT == 'GAUSS') THEN
  ! * Arrival grid = Gaussian grid
  !   (RDELX,RDELY) is given in degrees.
  NLAT(1)=32
  NLON(1)=64
  RLONC(1)=0._JPRB
  RLATC(1)=0._JPRB
  ! ky: right code seems to be RDELX(1)=180._JPRB/REAL(NLAT(1),JPRB); RDELY(1)=360._JPRB/REAL(NLON(1),JPRB)
  RDELX(1)=180._JPRB/REAL(NLAT(1)-1,JPRB)
  RDELY(1)=360._JPRB/REAL(NLON(1)-1,JPRB)
  NFPLUX=0
  NFPGUX=0
ELSE
  ! * Arrival grid = LALON grid
  !   (RDELX,RDELY) is given in degrees.
  DO J=1, NFPDOM
    IF     (CFPDOM(J) == 'HENORD') THEN
      NLAT(J)=60
      NLON(J)=180
      RLONC(J)=179._JPRB
      RLATC(J)=45._JPRB
      RDELX(J)=ABS(358._JPRB-0.0_JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(89.25_JPRB-0.75_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'HESUDC') THEN
      NLAT(J)=60
      NLON(J)=180
      RLONC(J)=179._JPRB
      RLATC(J)=-45._JPRB
      RDELX(J)=ABS(358._JPRB-0.0_JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(-89.25_JPRB+0.75_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'HESUDA') THEN
      NLAT(J)=30
      NLON(J)=90
      RLONC(J)=178._JPRB
      RLATC(J)=-45._JPRB
      RDELX(J)=ABS(356._JPRB-0.0_JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(-88.5_JPRB+1.5_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'ATLMED') THEN
      NLAT(J)=65
      NLON(J)=129
      RLONC(J)=-20._JPRB
      RLATC(J)=48.75_JPRB
      RDELX(J)=ABS(44._JPRB+84._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(72.75_JPRB-24.75_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'EURATL') THEN
      NLAT(J)=103
      NLON(J)=103
      RLONC(J)=2._JPRB
      RLATC(J)=45.75_JPRB
      RDELX(J)=ABS(36._JPRB+32._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(71.25_JPRB-20.25_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'ZONCOT') THEN
      NLAT(J)=81
      NLON(J)=81
      RLONC(J)=0.0_JPRB
      RLATC(J)=48.75_JPRB
      RDELX(J)=ABS(20._JPRB+20._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(63.75_JPRB-33.75_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'FRANCE') THEN
      NLAT(J)=61
      NLON(J)=61
      RLONC(J)=2._JPRB
      RLATC(J)=45.75_JPRB
      RDELX(J)=ABS(12._JPRB+8._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(53.25_JPRB-38.25_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'GLOB15') THEN
      NLAT(J)=121
      NLON(J)=240
      RLONC(J)=179.25_JPRB
      RLATC(J)=0.0_JPRB
      RDELX(J)=ABS(358.5_JPRB-0.0_JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(90._JPRB+90._JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'EURAT5') THEN
      NLAT(J)=105
      NLON(J)=149
      RLONC(J)=5._JPRB
      RLATC(J)=46._JPRB
      RDELX(J)=ABS(42._JPRB+32._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(72._JPRB-20._JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'ATOUR10') THEN
      NLAT(J)=81
      NLON(J)=166
      RLONC(J)=-17.5_JPRB
      RLATC(J)=40._JPRB
      RDELX(J)=ABS(65._JPRB+100._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(80._JPRB-0.0_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'EUROC25') THEN
      NLAT(J)=105
      NLON(J)=129
      RLONC(J)=1._JPRB
      RLATC(J)=48._JPRB
      RDELX(J)=ABS(17._JPRB+15._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(61._JPRB-35._JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'GLOB25') THEN
      NLAT(J)=73
      NLON(J)=144
      RLONC(J)=178.75_JPRB
      RLATC(J)=0.0_JPRB
      RDELX(J)=ABS(357.5_JPRB-0.0_JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(90._JPRB+90._JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'EURSUD') THEN
      NLAT(J)=41
      NLON(J)=54
      RLONC(J)=-19._JPRB/3._JPRB
      RLATC(J)=38.25_JPRB
      RDELX(J)=ABS(24._JPRB+34._JPRB/3._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(48.25_JPRB-28.25_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'EUREST') THEN
      NLAT(J)=39
      NLON(J)=73
      RLONC(J)=16._JPRB/3._JPRB
      RLATC(J)=50.75_JPRB
      RDELX(J)=ABS(88._JPRB/3._JPRB+56._JPRB/3._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(60.25_JPRB-41.25_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'GRID25') THEN
      NLAT(J)=21
      NLON(J)=41
      RLONC(J)=0.0_JPRB
      RLATC(J)=50._JPRB
      RDELX(J)=ABS(50._JPRB+50._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(75._JPRB-25._JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'MAROC') THEN
      NLAT(J)=158
      NLON(J)=171
      RLONC(J)=-6.975_JPRB
      RLATC(J)=31.05_JPRB
      RDELX(J)=ABS(5.85_JPRB+19.8_JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(42.9_JPRB-19.2_JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'OCINDIEN15') THEN
      NLAT(J)=67
      NLON(J)=89
      RLONC(J)=66._JPRB
      RLATC(J)=-16.5_JPRB
      RDELX(J)=ABS(132._JPRB-0.0_JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(33._JPRB+66._JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'REUNION05') THEN
      NLAT(J)=61
      NLON(J)=141
      RLONC(J)=65._JPRB
      RLATC(J)=-20._JPRB
      RDELX(J)=ABS(100._JPRB-30._JPRB)/REAL(NLON(J)-1,JPRB)
      RDELY(J)=ABS(-5._JPRB+35._JPRB)/REAL(NLAT(J)-1,JPRB)
    ELSEIF (CFPDOM(J) == 'GLOB05') THEN
      NLAT(J)=361
      NLON(J)=720
      RLONC(J)=179.75_JPRB
      RLATC(J)=0._JPRB
      RDELX(J)=0.5_JPRB
      RDELY(J)=0.5_JPRB
    ELSEIF (CFPDOM(J) == 'ATOUR05') THEN
      NLAT(J)=241
      NLON(J)=401
      RLONC(J)=0._JPRB
      RLATC(J)=20._JPRB
      RDELX(J)=0.5_JPRB
      RDELY(J)=0.5_JPRB
    ELSEIF (CFPDOM(J) == 'ATOURX05') THEN
      NLAT(J)=181
      NLON(J)=401
      RLONC(J)=0._JPRB
      RLATC(J)=35._JPRB
      RDELX(J)=0.5_JPRB
      RDELY(J)=0.5_JPRB
    ELSEIF (CFPDOM(J) == 'EURAT01') THEN
      NLAT(J)=521
      NLON(J)=741
      RLONC(J)=5._JPRB
      RLATC(J)=46._JPRB
      RDELX(J)=0.1_JPRB
      RDELY(J)=0.1_JPRB
    ELSE
      IF (LELAM) THEN
        NLON(J)=NDLUXG
        NLAT(J)=NDGUXG
        ! Find largest LALON domain included
        ZLON0_DG = ELON0
        ZLAT0_DG = ELAT0
        ZLONC_DG = ELONC
        ZLATC_DG = ELATC
        ZDELX = EDELX
        ZDELY = EDELY
        LLMRT = LMRT
        IF (.NOT.LRPLANE) THEN
          RLONC(J)=ZLONC_DG
          RLATC(J)=ZLATC_DG
          IF (.NOT.LREDEL_IN_METRES) THEN
            RDELX(J)=ZDELX*ZRD2DG
            RDELY(J)=ZDELY*ZRD2DG         
          ELSE
            IF (NFPOS /= 0) THEN
              IERR=IERR+1
              WRITE(UNIT=CL,FMT='(''ERROR IN SUFPD: EDELX and EDELY are not in the right unit, expected radians'')')
              WRITE(NULERR,*) CL
            ENDIF
          ENDIF
        ELSE
          ALLOCATE(ZGLON_RD(NDLUNG:NDLUXG,NDGUNG:NDGUXG))
          ALLOCATE(ZGLAT_RD(NDLUNG:NDLUXG,NDGUNG:NDGUXG))
          ALLOCATE(ZGM  (NDLUNG:NDLUXG,NDGUNG:NDGUXG))
          ALLOCATE(ZNORX(NDLUNG:NDLUXG,NDGUNG:NDGUXG))
          ALLOCATE(ZNORY(NDLUNG:NDLUXG,NDGUNG:NDGUXG))
          IROTEQ=-1_JPIM
          IF (LLMRT) IROTEQ=IROTEQ-1_JPIM
          ZLONR_RD=0._JPRB
          ZLATR_RD=0._JPRB
          ZBETA=0._JPRB
          ISOTRP=0_JPIM
          IGIVO=0_JPIM
          ! The next 4 ones are preinitialisation for safety:
          ZLON1_DG=0._JPRB
          ZLAT1_DG=0._JPRB
          ZLON2_DG=0._JPRB
          ZLAT2_DG=0._JPRB

          WRITE(NULOUT,*) 'Call EGGX_N by SUFPD'
          IF (LREDEL_IN_METRES) THEN
            WRITE(NULOUT,*) ' Info: input (ZDELX,ZDELY) to EGGX_N is in metres'
          ELSE
            WRITE(NULOUT,*) ' Info: input (ZDELX,ZDELY) to EGGX_N is in radians'
          ENDIF

          CALL EGGX_N(RPI,RA,IROTEQ,ZLONR_RD,ZLATR_RD,ZBETA,ZLON1_DG,ZLAT1_DG,ZLON2_DG,ZLAT2_DG,&
           & ZLON0_DG,ZLAT0_DG,ZRPK,NULOUT,ISOTRP,IGIVO,&
           & ZGLON_RD,ZGLAT_RD,ZGM,ZNORX,ZNORY,NDLUNG,&
           & NDLUXG,NDGUNG,NDGUXG,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
           & ZDELX,ZDELY,ZLONC_DG,ZLATC_DG)  
          ZLAMAX_RD= ZGLAT_RD(2,NDGUXG-1)
          ZLAMIN_RD= ZGLAT_RD(2,2)
          ZLOMAX_RD= ZGLON_RD(NDLUXG-1,2)
          ZLOMIN_RD= ZGLON_RD(2,2)
          DO JI=2,NDLUXG-1
            ZLAMAX_RD=MIN(ZGLAT_RD(JI,NDGUXG-1),ZLAMAX_RD)
            ZLAMIN_RD=MAX(ZGLAT_RD(JI,1+1),ZLAMIN_RD)
          ENDDO
          DO JI=2,NDGUXG-1
            ZLOMAX_RD=MIN(ZGLON_RD(NDLUXG-1,JI),ZLOMAX_RD)
            ZLOMIN_RD=MAX(ZGLON_RD(1+1,JI),ZLOMIN_RD)
          ENDDO
          RLATN(J)=(ZLAMAX_RD*ZRD2DG)-0.01_JPRB
          RLATS(J)=(ZLAMIN_RD*ZRD2DG)+0.01_JPRB
          RLONW(J)=(ZLOMIN_RD*ZRD2DG)+0.01_JPRB
          RLONE(J)=(ZLOMAX_RD*ZRD2DG)-0.01_JPRB
          IF (RLONE(J) < RLONW(J)) THEN
            RLONW(J)=RLONW(J)-360._JPRB
          ENDIF
          RLONC(J)=0.5_JPRB*(RLONW(J)+RLONE(J))
          RLATC(J)=0.5_JPRB*(RLATN(J)+RLATS(J))
          RDELX(J)=(RLONE(J)-RLONW(J))/REAL(NLON(J)-1,JPRB)
          RDELY(J)=(RLATN(J)-RLATS(J))/REAL(NLAT(J)-1,JPRB)
          DEALLOCATE(ZGLON_RD)
          DEALLOCATE(ZGLAT_RD)
          DEALLOCATE(ZGM)
          DEALLOCATE(ZNORX)
          DEALLOCATE(ZNORY)
        ENDIF
      ELSE
        NLAT(J)=0
        NLON(J)=0
        RLATC(J)=0.0_JPRB
        RLONC(J)=0.0_JPRB
        RDELX(J)=0.0_JPRB
        RDELY(J)=0.0_JPRB
      ENDIF
    ENDIF
  ENDDO
  NFPLUX=0
  NFPGUX=0
ENDIF

! width of I zone
NFPBZONL=8
NFPBZONG=8

! width of E' zone
NFPNOEXTZL=0
NFPNOEXTZG=0

IF (NFPBOYD == -1) THEN
! Boyd defaults; values < 0 are set to appropriate defaults after reading the namelist
  NFPBWX=11
  NFPBWY=11
  NFPBLX=-1
  NFPBLY=-1
  NFPBUX=-1
  NFPBUY=-1
  NFPBEX=-1
  NFPBEY=-1
ELSE
  NFPBWX=0
  NFPBWY=0
  NFPBEX=NLON(1)-NFPLUX
  NFPBEY=NLAT(1)-NFPGUX
  NFPBLX=1
  NFPBLY=1
  NFPBUX=NFPLUX
  NFPBUY=NFPGUX
ENDIF
RFPBSCAL=3.

!*       2. READ NAMELIST
!           -------------

IF (CFPFMT /= 'MODEL') THEN
  CALL POSNAM(NULNAM,'NAMFPD')
  READ(NULNAM,NAMFPD)
  IF (CFPFMT /= 'LELAM') THEN
    NFPLUX=0
    NFPGUX=0
    NFPBWX=0
    NFPBWY=0
  ENDIF
  IF (NFPBOYD == -1) THEN
!   Old-style management
    NLAT(:)=NFPGUX
    NLON(:)=NFPLUX
    IF (NFPBLX<0) NFPBLX=NFPBWX+1
    IF (NFPBUX<0) NFPBUX=NFPLUX-NFPBWX
    IF (NFPBEX<0) NFPBEX=NFPBWX
    IF (NFPBLY<0) NFPBLY=NFPBWY+1
    IF (NFPBUY<0) NFPBUY=NFPGUX-NFPBWY
    IF (NFPBEY<0) NFPBEY=NFPBWY
  ELSEIF (NFPBOYD == 1 .AND.((.NOT.LAGGED_BIPER).AND.LRAW_BIPER)) THEN
    NFPBEX=NLON(1)-NFPLUX
    NFPBEY=NLAT(1)-NFPGUX
    NFPBLX=NFPBWX+1
    NFPBLY=NFPBWY+1
    NFPBUX=NFPBWX+NFPLUX
    NFPBUY=NFPBWY+NFPGUX
  ELSE
!   Ignore a possible window. => interpolation and target grids will be identical,
!   with a dummy E zone in the interpolation grid
    NFPBWX=0
    NFPBWY=0
    NFPBEX=NLON(1)-NFPLUX
    NFPBEY=NLAT(1)-NFPGUX
    NFPBLX=1
    NFPBLY=1
    NFPBUX=NFPLUX
    NFPBUY=NFPGUX
  ENDIF
ENDIF

!     Compute RFPMS:
IF (.NOT.LELAM.AND.(CFPFMT == 'MODEL')) THEN
  ! * Arrival grid = departure grid = same Gaussian grid
  RFPMS(1)=RPI*RA/REAL(NDGLG,JPRB)
ELSEIF (.NOT.LELAM.AND.(CFPFMT == 'GAUSS')) THEN
  ! * Arrival grid and departure grid are Gaussian grids
  RFPMS(1)=RPI*RA/REAL(NLAT(1),JPRB)
ELSEIF (LELAM.AND.(CFPFMT == 'LELAM'.OR.CFPFMT == 'MODEL')) THEN
  ! * Arrival grid = LELAM grid
  RFPMS(1)=SQRT(0.5_JPRB*(RDELX(1)*RDELX(1)+RDELY(1)*RDELY(1)))
ELSEIF (.NOT.LELAM.AND.CFPFMT == 'LELAM') THEN
  ! * Arrival grid = LELAM grid
  RFPMS(1)=SQRT(0.5_JPRB*(RDELX(1)*RDELX(1)+RDELY(1)*RDELY(1)))
ELSEIF (LELAM.AND.CFPFMT == 'GAUSS') THEN
  ! * Arrival grid = Gaussian grid
  RFPMS(1)=(RPI*RA/180._JPRB)*SQRT(0.5_JPRB*(RDELX(1)*RDELX(1)+RDELY(1)*RDELY(1)))
ELSE
  ! * Arrival grid = LALON grid
  DO J=1, NFPDOM
    RFPMS(J)=(RPI*RA/180._JPRB)*SQRT(0.5_JPRB*(RDELX(J)*RDELX(J)+RDELY(J)*RDELY(J)))
  ENDDO
ENDIF

!     Calculate corners whenever appropriate
IF (CFPFMT == 'LALON') THEN
  DO J=1,NFPDOM
    RLATS(J)=RLATC(J)-RDELY(J)*0.5_JPRB*REAL(NLAT(J)-1,JPRB)
    RLATN(J)=RLATC(J)+RDELY(J)*0.5_JPRB*REAL(NLAT(J)-1,JPRB)
    RLONW(J)=MOD(RLONC(J)-RDELX(J)*0.5_JPRB*REAL(NLON(J)-1,JPRB),360._JPRB)
    RLONE(J)=MOD(RLONC(J)+RDELX(J)*0.5_JPRB*REAL(NLON(J)-1,JPRB),360._JPRB)
    IF (RLONW(J) >= 360._JPRB) RLONW(J)=RLONW(J)-360._JPRB
    IF (RLONE(J) >= 360._JPRB) RLONE(J)=RLONE(J)-360._JPRB
  ENDDO
ENDIF

!*       3. CHECK VALUES
!           ------------

IERR=0
CL=' '
DO J=1, NFPDOM
  IF ((RLATC(J) < (-90._JPRB-ZEPS)).OR.(RLATC(J) > (90._JPRB+ZEPS))) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' RLATC('',I2,'') = '',F6.1,&
     & '' OUT OF [-90.,90.]'')') J, RLATC(J)  
    WRITE(NULERR,*) CL
  ENDIF
  IF ((RLONC(J) < (-360._JPRB-ZEPS)).OR.(RLONC(J) > (360._JPRB+ZEPS)))THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' RLONC('',I2,'') = '',F6.1,&
     & '' OUT OF [-360.,360.]'')') J, RLONC(J)  
    WRITE(NULERR,*) CL
  ENDIF
  IF (CFPFMT == 'LALON') THEN
    IF (RLATS(J) < (-90._JPRB-ZEPS) .OR. RLATS(J) > (90._JPRB+ZEPS)) THEN
      IERR=IERR+1
      WRITE(UNIT=CL,FMT='('' MINIMUM LATITUDE '',F6.1,'' OF DOMAIN '',I2,&
       & '' OUT OF [-90.,90.]'')') RLATS(J), J  
      WRITE(NULERR,*) CL
    ENDIF
    IF (RLATN(J) < (-90._JPRB-ZEPS) .OR. RLATN(J) > (90._JPRB+ZEPS)) THEN
      IERR=IERR+1
      WRITE(UNIT=CL,FMT='('' MAXIMUM LATITUDE '',F6.1,'' OF DOMAIN '',I2,&
       & '' OUT OF [-90.,90.]'')') RLATN(J), J  
      WRITE(NULERR,*) CL
    ENDIF
    IF (RLONW(J) < (-360._JPRB-ZEPS) .OR. RLONW(J) > (360._JPRB+ZEPS)) THEN
      IERR=IERR+1
      WRITE(UNIT=CL,FMT='('' MINIMUM LONGITUDE '',F6.1,'' OF DOMAIN '',I2,&
       & '' OUT OF [-360.,360.]'')') RLONW(J), J  
      WRITE(NULERR,*) CL
    ENDIF
    IF (RLONE(J) < (-360._JPRB-ZEPS) .OR. RLONE(J) > (360._JPRB+ZEPS)) THEN
      IERR=IERR+1
      WRITE(UNIT=CL,FMT='('' MAXIMUM LONGITUDE '',F6.1,'' OF DOMAIN '',I2,&
       & '' OUT OF [-360.,360.]'')') RLONE(J), J  
      WRITE(NULERR,*) CL
    ENDIF
  ENDIF
ENDDO

CL=' '
DO J=1, NFPDOM
  IF (NLAT(J) < 1) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' NLAT('',I2,'') = '',I5,&
     & '' LESS THAN 1 !'')') J,NLAT(J)  
    WRITE(NULERR,*) CL
  ENDIF
  IF (NLON(J) < 1) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='('' NLON('',I2,'') = '',I5,&
     & '' LESS THAN 1 !'')') J,NLON(J)  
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

! Boyd checks (only for old-style management)
IF (NFPBOYD == -1) THEN
  ! check if G+P zone is still in C+I zone
  IF (NFPBLX<=NFPBWX.OR.NFPBLY<=NFPBWY) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='(''ERROR : NFPBWX > NFPBLX and/or NFPBWY > NFPBLY'')') 
    WRITE(NULERR,*) CL
  ENDIF
  ! check what ?
  IF (NFPBUX>NFPLUX-NFPBWX.OR.NFPBUY>NFPGUX-NFPBWY) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='(''ERROR : NFPBUX > NFPLUX-NFPBWX and/or NFPBUY > NFPGUX-NFPBWY'')')
    WRITE(NULERR,*) CL
  ENDIF
  ! check if technical E-zone (E) is smaller than the scientific E-zone (W)
  IF (NFPBWX<NFPBEX .OR. NFPBWY<NFPBEY ) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='(''ERROR : NFPBWX<NFPBEX or NFPBWY<NFPBEY'')')
    WRITE(NULERR,*) CL
  ENDIF
  ! check if remainder of E-zone (W-E) can be divided into left and right zones
  IF (MODULO(NFPBWX-NFPBEX,2) /= 0 .OR. MODULO(NFPBWY-NFPBEY,2) /=0 ) THEN
    IERR=IERR+1
    WRITE(UNIT=CL,FMT='(''ERROR : NFPBWX-NFPBEX and NFPBWY-NFPBEY should be even numbers'')')
    WRITE(NULERR,*) CL
  ENDIF
ENDIF

!*       4. PRINT OUT FINAL VALUES
!           ----------------------

IF(LTRACEFP) THEN
  WRITE(NULOUT,*) ' '
  WRITE(UNIT=NULOUT,FMT='('' --- Printings in SUFPD (module YOMFPD)'')')
  WRITE(UNIT=NULOUT,FMT='('' Angles RLATN, RLATS, RLONW, RLONE, RLONC, RLATC are in degrees '')')
  IF (NFPDOM > 0) THEN
    IF (CFPFMT == 'LALON') THEN
      WRITE(UNIT=NULOUT,FMT='('' &
       & ( J CFPDOM      RLATN   RLATS   RLONW   RLONE  NLAT NLON  RLONC  &
       & RLATC      RDELX     RDELY     RFPMS)'')')  
      DO J=1,NFPDOM
        WRITE(UNIT=NULOUT,FMT='('' ('',I2,1X,A9,4F8.2,2I5,2F8.2,3F10.2'')'')')&
         & J,CFPDOM(J),RLATN(J),RLATS(J),RLONW(J),RLONE(J),NLAT(J),NLON(J),&
         & RLONC(J),RLATC(J),RDELX(J),RDELY(J),RFPMS(J)
      ENDDO
    ELSE
      WRITE(UNIT=NULOUT,FMT='('' &
       & ( J CFPDOM      NLAT NLON   RLONC   RLATC      RDELX     RDELY     RFPMS)'')')  
      WRITE(UNIT=NULOUT,FMT='('' ('',I2,1X,A10,2I5,2F8.2,3F10.2'')'')')&
       & (J,CFPDOM(J),NLAT(J),NLON(J),RLONC(J),RLATC(J),RDELX(J),RDELY(J),RFPMS(J),&
       & J=1,NFPDOM)  
    ENDIF
    WRITE(UNIT=NULOUT,FMT='('' NFPLUX = '',I4,'' NFPGUX = '',I4, &
     & '' NFPNOEXTZL = '',I4,'' NFPNOEXTZG = '',I4)') NFPLUX,NFPGUX,NFPNOEXTZL,NFPNOEXTZG
    WRITE (NULOUT,*) 'NFPBWX = ',NFPBWX,'; NFPBLX = ',NFPBLX,'; NFPBUX = ',NFPBUX,'; NFPBEX = ',NFPBEX
    WRITE (NULOUT,*) 'NFPBWY = ',NFPBWY,'; NFPBLY = ',NFPBLY,'; NFPBUY = ',NFPBUY,'; NFPBEY = ',NFPBEY
  ENDIF
ENDIF

IF (IERR > 0) CALL ABOR1('SUFPD: ABOR1 CALLED')

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPD',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUFPD
