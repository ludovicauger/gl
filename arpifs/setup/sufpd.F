      SUBROUTINE SUFPD


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NDLSUR   ,NDGUN    ,NDGUX    ,NDLUN    ,NDLUX
      USE YEMDIM   , ONLY : NBZONG   ,NBZONL
      USE YOMFPC   , ONLY : CFPFMT   ,CFPDOM   ,NFPDOM   ,NDOMFP
      USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,
     &            RLONW    ,RLONE    ,NFPSIZEG ,NFPLUN   ,NFPLUX   ,
     &            NFPGUN   ,NFPGUX   ,NFPGP    ,NFPZONL  ,NFPZONG  ,
     &            NFPD1
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,EBETA
      USE YOMCT0   , ONLY : LFPART2  ,LELAM
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMARG   , ONLY : NARGS    ,UGEMU    ,UBETA

#ifdef DOC

!**** *SUFPD*  - INITIALIZE FULL-POS HORIZONTAL SUBDOMAINS

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMFPD AND CHECKS IT.
!        COMPUTES TOTAL NUMBER OF OUTPUT POINTS (INCLUDING THE POLES IF
!        THE OUTPUT GRID IS GAUSSIAN).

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
!     ------------------------------------------------------------------
#endif

      IMPLICIT LOGICAL(L)
#include "namfpd.h"
#include "nemgeo.h"

      CHARACTER*39 CL
      REAL, ALLOCATABLE :: ZGGM(:,:), ZZGNY(:,:), ZZGNX(:,:)
      REAL, ALLOCATABLE :: ZZGLAM(:,:), ZZGLAT(:,:)
!     ------------------------------------------------------------------

      ZEPS=EPSILON(1.)*100.

!*       1. SET DEFAULT VALUES
!           -------------------

      IF (.NOT.LELAM.AND.(CFPFMT.EQ.'GAUSS'.OR.CFPFMT.EQ.'MODEL')) THEN
!       Default values as the global model
        NLAT(1)=NDGL
        NLON(1)=NDLON
        RLATN(1)=90.
        RLATS(1)=-90.
        RLONW(1)=0.
        RLONE(1)=360.
        NFPLUN=0
        NFPLUX=0
        NFPGUN=0
        NFPGUX=0
        NFPZONL=0
        NFPZONG=0
      ELSEIF (LELAM.AND.(CFPFMT.EQ.'LELAM'.OR.CFPFMT.EQ.'MODEL')) THEN
!       Default values as the LAM model
        IF (NDOMFP.EQ.0) THEN
          NLAT(1)=NDGUX-NDGUN+1
          NLON(1)=NDLUX-NDLUN+1
        ELSE
          NLAT(1)=NDGL
          NLON(1)=NDLON
        ENDIF
        NFPLUN=NDLUN
        NFPLUX=NDLUX
        NFPGUN=NDGUN
        NFPGUX=NDGUX
        NFPZONL=NBZONL
        NFPZONG=NBZONG
        IF (NARGS.NE.0.OR.LFPART2) THEN
          RLATS(1)=MOD(UGEMU(5)*180./RPI,360.)
          RLONW(1)=MOD(UGEMU(4)*180./RPI,360.)
          RLATN(1)=MOD(UGEMU(7)*180./RPI,360.)
          RLONE(1)=MOD(UGEMU(6)*180./RPI,360.)
          IF (RLATS(1).GT.180.+ZEPS) THEN
            RLATS(1)=RLATS(1)-360.
          ENDIF
          IF (RLATN(1).GT.180.+ZEPS) THEN
            RLATN(1)=RLATN(1)-360.
          ENDIF
          IF (RLONW(1).GT.180.+ZEPS) THEN
            RLONW(1)=RLONW(1)-360.
          ENDIF
          IF (RLONE(1).GT.180.+ZEPS) THEN
            RLONE(1)=RLONE(1)-360.
          ENDIF
        ELSE
          CALL POSNAM(NULNAM,'NEMGEO')
          READ(NULNAM,NEMGEO)
          RLATS(1)=ELAT1
          RLONW(1)=ELON1
          RLATN(1)=ELAT2
          RLONE(1)=ELON2
        ENDIF
      ELSEIF (.NOT.LELAM.AND.CFPFMT.EQ.'LELAM') THEN
        IF     (CFPDOM(1).EQ.'BELG') THEN
          NLAT(1)=72
          NLON(1)=72
          RLATN(1)=53.62576250095276
          RLATS(1)=47.00552234610564
          RLONW(1)=359.7271331650663
          RLONE(1)=10.81654377459938
          NFPLUN=1
          NFPGUN=1
          NFPZONL=8
          NFPZONG=8
          IF (NDOMFP.EQ.0) THEN
            NFPLUX=72
            NFPGUX=72
          ELSE
            NFPLUX=61
            NFPGUX=61
          ENDIF
        ELSEIF (CFPDOM(1).EQ.'SLOV') THEN
          NLAT(1)=48
          NLON(1)=48
          RLATN(1)=50.31862495
          RLATS(1)=41.48230800
          RLONW(1)=8.11809117
          RLONE(1)=19.87921810
          NFPLUN=1
          NFPGUN=1
          NFPZONL=8
          NFPZONG=8
          IF (NDOMFP.EQ.0) THEN
            NFPLUX=48
            NFPGUX=48
          ELSE
            NFPLUX=37
            NFPGUX=37
          ENDIF
        ELSEIF (CFPDOM(1).EQ.'MARO') THEN
          NLAT(1)=160
          NLON(1)=160
          RLATN(1)=43.03274783
          RLATS(1)=18.41928424
          RLONW(1)=-19.89127081
          RLONE(1)=9.83167877
          NFPLUN=1
          NFPGUN=1
          NFPZONL=8
          NFPZONG=8
          IF (NDOMFP.EQ.0) THEN
            NFPLUX=160
            NFPGUX=160
          ELSE
            NFPLUX=149
            NFPGUX=149
          ENDIF
        ELSEIF (CFPDOM(1).EQ.'OPMA') THEN
          NLAT(1)=108
          NLON(1)=108
          RLATN(1)=43.84932233
          RLATS(1)=17.32436063
          RLONW(1)=-20.79065513
          RLONE(1)=11.39205009
          NFPLUN=1
          NFPGUN=1
          NFPZONL=8
          NFPZONG=8
          IF (NDOMFP.EQ.0) THEN
            NFPLUX=108
            NFPGUX=108
          ELSE
            NFPLUX=97
            NFPGUX=97
          ENDIF
        ELSEIF (CFPDOM(1).EQ.'LACE') THEN
          NLAT(1)=192
          NLON(1)=216
          RLATN(1)=56.04274264
          RLATS(1)=33.07606553
          RLONW(1)=1.16026046
          RLONE(1)=41.19323585
          NFPLUN=1
          NFPGUN=1
          NFPZONL=8
          NFPZONG=8
          IF (NDOMFP.EQ.0) THEN
            NFPLUX=216
            NFPGUX=192
          ELSE
            NFPLUX=205
            NFPGUX=181
          ENDIF
        ELSEIF (CFPDOM(1).EQ.'ROUM') THEN
          NLAT(1)=72
          NLON(1)=72
          RLATN(1)=52.86547894
          RLATS(1)=35.28895004
          RLONW(1)=14.16917554
          RLONE(1)=39.71861793
          NFPLUN=1
          NFPLUX=61
          NFPGUN=1
          NFPGUX=61
          NFPZONL=8
          NFPZONG=8
          IF (NDOMFP.EQ.0) THEN
            NFPLUX=72
            NFPGUX=72
          ELSE
            NFPLUX=61
            NFPGUX=61
          ENDIF
        ELSEIF (CFPDOM(1).EQ.'FRAN') THEN
          NLAT(1)=200
          NLON(1)=200
          RLATN(1)=54.97543335
          RLATS(1)=33.66090012
          RLONW(1)=-11.17915630
          RLONE(1)=19.64583206
          NFPLUN=1
          NFPLUX=189
          NFPGUN=1
          NFPGUX=189
          NFPZONL=8
          NFPZONG=8
          IF (NDOMFP.EQ.0) THEN
            NFPLUX=200
            NFPGUX=200
          ELSE
            NFPLUX=189
            NFPGUX=189
          ENDIF
        ELSE
!           Old domain ALADIN-FRANCE
          NLAT(1)=180
          NLON(1)=180
          RLATN(1)=55.02332687
          RLATS(1)=36.20003128
          RLONW(1)=-9.18826294
          RLONE(1)=19.26073265
          NFPLUN=1
          NFPLUX=169
          NFPGUN=1
          NFPGUX=169
          NFPZONL=8
          NFPZONG=8
          IF (NDOMFP.EQ.0) THEN
            NFPLUX=180
            NFPGUX=180
          ELSE
            NFPLUX=169
            NFPGUX=169
          ENDIF
        ENDIF
      ELSEIF (LELAM.AND.CFPFMT.EQ.'GAUSS') THEN
        NLAT(1)=32
        NLON(1)=64
        RLATN(1)=90.
        RLATS(1)=-90.
        RLONW(1)=0.
        RLONE(1)=360.
        NFPLUN=0
        NFPLUX=0
        NFPGUN=0
        NFPGUX=0
        NFPZONL=0
        NFPZONG=0
      ELSE
        DO J=1, NFPDOM
          IF     (CFPDOM(J).EQ.'HENORD') THEN
            NLAT(J)=60
            NLON(J)=180
            RLATN(J)=89.25
            RLATS(J)=0.75
            RLONW(J)=0.
            RLONE(J)=358.
          ELSEIF (CFPDOM(J).EQ.'HESUDC') THEN
            NLAT(J)=60
            NLON(J)=180
            RLATN(J)=-0.75
            RLATS(J)=-89.25
            RLONW(J)=0.
            RLONE(J)=358.
          ELSEIF (CFPDOM(J).EQ.'HESUDA') THEN
            NLAT(J)=30
            NLON(J)=90
            RLATN(J)=-1.5
            RLATS(J)=-88.5
            RLONW(J)=0.
            RLONE(J)=356.
          ELSEIF (CFPDOM(J).EQ.'ATLMED') THEN
            NLAT(J)=65
            NLON(J)=129
            RLATN(J)=72.75
            RLATS(J)=24.75
            RLONW(J)=-84.
            RLONE(J)=44.
          ELSEIF (CFPDOM(J).EQ.'EURATL') THEN
            NLAT(J)=103
            NLON(J)=103
            RLATN(J)=71.25
            RLATS(J)=20.25
            RLONW(J)=-32.
            RLONE(J)=36.
          ELSEIF (CFPDOM(J).EQ.'ZONCOT') THEN
            NLAT(J)=81
            NLON(J)=81
            RLATN(J)=63.75
            RLATS(J)=33.75
            RLONW(J)=-20.
            RLONE(J)=20.
          ELSEIF (CFPDOM(J).EQ.'FRANCE') THEN
            NLAT(J)=61
            NLON(J)=61
            RLATN(J)=53.25
            RLATS(J)=38.25
            RLONW(J)=-8.
            RLONE(J)=12.
          ELSEIF (CFPDOM(J).EQ.'GLOB15') THEN
            NLAT(J)=121
            NLON(J)=240
            RLATN(J)=90.
            RLATS(J)=-90.
            RLONW(J)=0.
            RLONE(J)=358.5
          ELSEIF (CFPDOM(J).EQ.'EURAT5') THEN
            NLAT(J)=105
            NLON(J)=149
            RLATN(J)=72.
            RLATS(J)=20.
            RLONW(J)=-32.
            RLONE(J)=42.
          ELSEIF (CFPDOM(J).EQ.'ATOUR10') THEN
            NLAT(J)=81
            NLON(J)=166
            RLATN(J)=80.
            RLATS(J)=0.
            RLONW(J)=-100.
            RLONE(J)=65.
          ELSEIF (CFPDOM(J).EQ.'EUROC25') THEN
            NLAT(J)=105
            NLON(J)=129
            RLATN(J)=61.
            RLATS(J)=35.
            RLONW(J)=-15.
            RLONE(J)=17.
          ELSEIF (CFPDOM(J).EQ.'GLOB25') THEN
            NLAT(J)=73
            NLON(J)=144
            RLATN(J)=90.
            RLATS(J)=-90.
            RLONW(J)=0.
            RLONE(J)=357.5
          ELSEIF (CFPDOM(J).EQ.'EURSUD') THEN
            NLAT(J)=41
            NLON(J)=54
            RLATN(J)=48.25
            RLATS(J)=28.25
            RLONW(J)=-34./3.
            RLONE(J)=24.
          ELSEIF (CFPDOM(J).EQ.'EUREST') THEN
            NLAT(J)=39
            NLON(J)=73
            RLATN(J)=60.25
            RLATS(J)=41.25
            RLONW(J)=-56./3.
            RLONE(J)=88./3.
          ELSEIF (CFPDOM(J).EQ.'GRID25') THEN
            NLAT(J)=21
            NLON(J)=41
            RLATN(J)=75.
            RLATS(J)=25.
            RLONW(J)=-50.
            RLONE(J)=50.
          ELSEIF (CFPDOM(J).EQ.'MAROC') THEN
            NLAT(J)=158
            NLON(J)=171
            RLATN(J)=42.90
            RLATS(J)=19.20
            RLONW(J)=-19.80
            RLONE(J)=5.85
          ELSE
            IF (LELAM) THEN
              IF (NDOMFP.EQ.0) THEN
                NLAT(J)=NDGUX-NDGUN+1
                NLON(J)=NDLUX-NDLUN+1
              ELSE
                NLAT(J)=NDGL
                NLON(J)=NDLON
              ENDIF
!             Find largest LALON domain included
              IF (NARGS.NE.0.OR.LFPART2) THEN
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
                ERPK  = 1.
                ELONR = 0.
                ELATR = 0.
                EBETA = 0.
                ELON1 =-10.32313683
                ELAT1 = 24.28385931
                ELON2 = 44.06090882
                ELAT2 = 59.28475399
                ELON0 = 10.
                ELAT0 = 60.
                CALL POSNAM(NULNAM,'NEMGEO')
                READ(NULNAM,NEMGEO)
                IROTEQ=NROTEQ
                ISOTRP=NSOTRP
                IGIV0 =NGIV0
                ZRPK  =ERPK
                ZLONR =ELONR*RPI/180.
                ZLATR =ELATR*RPI/180.
                ZBETA =EBETA*RPI/180.
                ZLON1 =ELON1*RPI/180.
                ZLAT1 =ELAT1*RPI/180.
                ZLON2 =ELON2*RPI/180.
                ZLAT2 =ELAT2*RPI/180.
                ZLON0 =ELON0*RPI/180.
                ZLAT0 =ELAT0*RPI/180.
              ENDIF
              ALLOCATE(ZGGM  (0:NDLSUR,NDGSA:NDGEN))
              ALLOCATE(ZZGNX (0:NDLSUR,NDGSA:NDGEN))
              ALLOCATE(ZZGNY (0:NDLSUR,NDGSA:NDGEN))
              ALLOCATE(ZZGLAM(0:NDLSUR,NDGSA:NDGEN))
              ALLOCATE(ZZGLAT(0:NDLSUR,NDGSA:NDGEN))
              CALL EGGX(RPI,RA,IROTEQ,ZLONR,ZLATR,ZBETA,ZLON1,ZLAT1,
     &                  ZLON2,ZLAT2,ZLON0,ZLAT0,ZRPK,NULOUT,ISOTRP,
     &                  IGIV0,ZZGLAM,ZZGLAT,ZGGM,ZZGNX,ZZGNY,0,NDLSUR,
     &                  NDGSA,NDGEN,NDLUN,NDLUX,NDGUN,NDGUX,ZDELX,ZDELY)
              ZLAMAX= ZZGLAT(NDLUN+1,NDGUX-1)
              ZLAMIN= ZZGLAT(NDLUN+1,NDGUN+1)
              ZLOMAX= ZZGLAM(NDLUX-1,NDGUN+1)
              ZLOMIN= ZZGLAM(NDLUN+1,NDGUN-1)
              DO JI=NDLUN+1,NDLUX-1
                ZLAMAX=MIN(ZZGLAT(JI,NDGUX-1),ZLAMAX)
                ZLAMIN=MAX(ZZGLAT(JI,NDGUN+1),ZLAMIN)
              ENDDO
              DO JI=NDGUN+1,NDGUX-1
                ZLOMAX=MIN(ZZGLAM(NDLUX-1,JI),ZLOMAX)
                ZLOMIN=MAX(ZZGLAM(NDLUN+1,JI),ZLOMIN)
              ENDDO
              RLATN(J)=(ZLAMAX*180./RPI)-0.01
              RLATS(J)=(ZLAMIN*180./RPI)+0.01
              RLONW(J)=(ZLOMIN*180./RPI)+0.01
              RLONE(J)=(ZLOMAX*180./RPI)-0.01
              IF (RLONE(J).LT.RLONW(J)) THEN
                RLONW(J)=RLONW(J)-360.
              ENDIF
              DEALLOCATE(ZGGM)
              DEALLOCATE(ZZGNX)
              DEALLOCATE(ZZGNY)
              DEALLOCATE(ZZGLAM)
              DEALLOCATE(ZZGLAT)
            ELSE
              NLAT(J)=0
              NLON(J)=0
              RLATN(J)=0.
              RLATS(J)=0.
              RLONW(J)=0.
              RLONE(J)=0.
            ENDIF
          ENDIF
        ENDDO
        NFPLUN=0
        NFPLUX=0
        NFPGUN=0
        NFPGUX=0
        NFPZONL=0
        NFPZONG=0
      ENDIF


!*       2. READ NAMELIST
!           -------------

      IF (CFPFMT.NE.'MODEL') THEN
        CALL POSNAM(NULNAM,'NAMFPD')
        READ(NULNAM,NAMFPD)
        IF (CFPFMT.NE.'LELAM') THEN
          NFPLUN=0
          NFPLUX=0
          NFPGUN=0
          NFPGUX=0
          NFPZONL=0
          NFPZONG=0
        ENDIF
      ENDIF


!*       3. CHECK VALUES
!           ------------


      IERR=0
      CL=' '
      DO J=1, NFPDOM
        IF ((RLATN(J).LT.(-90.-ZEPS)).OR.(RLATN(J).GT.(90.+ZEPS))) THEN
          IERR=IERR+1
          WRITE(UNIT=CL,FMT='('' RLATN('',I2,'') = '',F6.1,
     &     '' OUT OF [-90.,90.]'')') J, RLATN(J)
          WRITE(NULERR,*) CL
        ENDIF
        IF ((RLATS(J).LT.(-90.-ZEPS)).OR.(RLATS(J).GT.(90.+ZEPS))) THEN
          IERR=IERR+1
          WRITE(UNIT=CL,FMT='('' RLATS('',I2,'') = '',F6.1,
     &     '' OUT OF [-90.,90.]'')') J, RLATS(J)
          WRITE(NULERR,*) CL
        ENDIF
        IF ((RLONW(J).LT.(-360.-ZEPS)).OR.(RLONW(J).GT.(360.+ZEPS))) 
     &   THEN
          IERR=IERR+1
          WRITE(UNIT=CL,FMT='('' RLONW('',I2,'') = '',F6.1,
     &     '' OUT OF [-360.,360.]'')') J, RLONW(J)
          WRITE(NULERR,*) CL
        ENDIF
        IF ((RLONE(J).LT.(-360.-ZEPS)).OR.(RLONE(J).GT.(360.+ZEPS))) 
     &   THEN
          IERR=IERR+1
          WRITE(UNIT=CL,FMT='('' RLONE('',I2,'') = '',F6.1,
     &     '' OUT OF [-360.,360.]'')') J, RLONE(J)
          WRITE(NULERR,*) CL
        ENDIF
      ENDDO

      CL=' '
      DO J=1, NFPDOM
        IF (RLATN(J).LT.RLATS(J)) THEN
          IERR=IERR+1
          WRITE(UNIT=CL,FMT='('' RLATN('',I2,'') = '',F5.1,
     &     '' < RLATS('',I2,'') = '',F5.1)') J,RLATN(J),J,RLATS(J)
          WRITE(NULERR,*) CL
        ENDIF
        IF (RLONE(J).LT.RLONW(J)) THEN
          IERR=IERR+1
          WRITE(UNIT=CL,FMT='('' RLONE('',I2,'') = '',F5.1,
     &     '' < RLONW('',I2,'') = '',F5.1)') J,RLONE(J),J,RLONW(J)
          WRITE(NULERR,*) CL
        ENDIF
      ENDDO

      CL=' '
      DO J=1, NFPDOM
        IF (NLAT(J).LT.1) THEN
          IERR=IERR+1
          WRITE(UNIT=CL,FMT='('' NLAT('',I2,'') = '',I5,
     &     '' LESS THAN 1 !!!'')') J,NLAT(J)
          WRITE(NULERR,*) CL
        ENDIF
        IF (NLON(J).LT.1) THEN
          IERR=IERR+1
          WRITE(UNIT=CL,FMT='('' NLON('',I2,'') = '',I5,
     &     '' LESS THAN 1 !!!'')') J,NLON(J)
          WRITE(NULERR,*) CL
        ENDIF
      ENDDO

      IF (IERR.GT.0) CALL ABOR1('SUFPD: ABOR1 CALLED')


!*       4. COMPUTE TOTAL NUMBER OF OUTPUT POINTS
!           -------------------------------------



      IF (CFPFMT.EQ.'LELAM'.OR.(LELAM.AND.(CFPFMT.EQ.'MODEL'))) THEN
        DO J=1, NFPDOM
          NFPSIZEG(J)=(NFPLUX-NFPLUN+1)*(NFPGUX-NFPGUN+1)
        ENDDO
      ELSE
        DO J=1, NFPDOM
          NFPSIZEG(J)=NLAT(J)*NLON(J)
        ENDDO
      ENDIF

      NFPGP=0
      DO J=1, NFPDOM
        NFPGP=NFPGP+NFPSIZEG(J)
      ENDDO

      IF (CFPFMT.EQ.'LELAM'.OR.(LELAM.AND.(CFPFMT.EQ.'MODEL'))) THEN
        NFPD1=NLON(1)*NLAT(1)
        IF (NDOMFP.EQ.0.AND.NFPD1.NE.NFPGP) THEN
          CALL ABOR1('NDOMFP=0 BUT EXTENTION ZONE EXISTS')
        ENDIF
      ELSEIF (CFPFMT.EQ.'GAUSS'.OR.
     &        (.NOT.LELAM.AND.(CFPFMT.EQ.'MODEL'))) THEN
        NFPD1=NLON(1)*(NLAT(1)+2)
      ELSE
        NFPD1=NFPGP
      ENDIF


!*       5. PRINT OUT FINAL VALUES
!           ----------------------


      WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPD'')')
      IF (NFPDOM.GT.0) THEN
        WRITE(UNIT=NULOUT,FMT=
     &   '('' (J CFPDOM NLAT NLON RLATN RLATS RLONW RLONE NFPSIZEG)'')')
        WRITE(UNIT=NULOUT,FMT='(2('' ('',I2,1X,A7,2I5,4F8.2,I7,'')''))')
     &      (J,CFPDOM(J),NLAT(J),NLON(J),RLATN(J),RLATS(J),RLONW(J),
     &       RLONE(J),NFPSIZEG(J),J=1,NFPDOM)
        WRITE(UNIT=NULOUT,FMT='('' NFPGP = '',I7,
     &   '' NFPLUN = '',I4,'' NFPLUX = '',I4,'' NFPGUN = '',I4,
     &   '' NFPGUX = '',I4,'' NFPZONL = '',I4,'' NFPZONG = '',I4)')
     &   NFPGP,NFPLUN,NFPLUX,NFPGUN,NFPGUX,
     &   NFPZONL,NFPZONG
        WRITE(UNIT=NULOUT,FMT='('' NFPD1 = '',I7)')NFPD1
      ENDIF


      RETURN
      END SUBROUTINE SUFPD
