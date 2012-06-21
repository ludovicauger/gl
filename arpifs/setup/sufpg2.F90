SUBROUTINE SUFPG2(KFPRGP,LDSAME,LDPOSHOR,PFPLA,PFPLO,PFPGM,PFPNORX,PFPNORY)
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LELAM    ,LRPLANE
USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDLSUR   ,NDGUN    ,&
            &NDGUX    ,NDLUN    ,NDLUX    ,NDGLG
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,&
            &RLONW    ,RLONE    ,NFPLUN   ,NFPLUX   ,NFPGUN   ,&
            &NFPGUX
USE YOMFPG   , ONLY : NFPRGRI  ,RFPMU    ,RFPDX    ,RFPDY    ,&
            &NFPTTYP  ,NFPROTEQ ,NFPSOTRP ,NFPGIV0  ,FPMUCEN  ,&
            &FPLOCEN  ,FPSTRET  ,FPBETA   ,FPLONR   ,FPLATR   ,&
            &FPLON0   ,FPLAT0   ,FPRPK    ,LFPMAP   ,&
            &FPLX     ,FPLY
USE YOMGEM   , ONLY : NSTTYP   ,RMUCEN   ,RLOCEN   ,RSTRET   ,&
            &NLOENG   ,NGPTOTG
USE YOMCST   , ONLY : RPI      ,RA
USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,&
            &ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,&
            &ELAT2    ,ELON0    ,ELAT0    ,EDELX    ,EDELY    ,&
            &EBETA    ,LMAP
USE YOMLEG   , ONLY : RMU

#ifdef DOC
!**** *SUFPG2*  - INITIALIZE OUTPUT GEOMETRY ARRAYS (Full-POS)

!     PURPOSE.
!     --------
!        COMPUTES THE COORDINATES OF OUTPUT POINTS IN THE GEOMETRY OF THE
!        MODEL, THE OUTPUT MAP FACTOR AND THE RELATIVE ROTATION MATRIX.
!        WHEN AN OUTPUT POINT IS AT A GEOGRAPHICAL POLE, 
!        THE EQUATION OF THE COMPASS IS DEGENERATING, 
!        SO A DIRECT (AND EXACT) COMPUTATION IS NEEDED.


!**   INTERFACE. *CALL* *SUFPG2*
!     ----------

!        EXPLICIT ARGUMENTS :
!        ------------------
!         All dummy arguments are DM-global.

!         INPUT:
!         KFPRGP           : number of points on the (complete) output grid(s) 
!         LDSAME           : .TRUE. if the input grid is the same as the output grid

!         OUTPUT:
!         LDPOSHOR         : .TRUE. if actual horizontal processing
!         PFPLA, PFPLO     : relative locations (latitudes/longitudes or x/y) 
!                            of output points
!         PFPGM            : output map factor
!         PFPNORX, PFPNORY : relative rotation matrix        

!        IMPLICIT ARGUMENTS
!        ------------------
!        PARDIM, YOMDIM
!        PARFPOS
!        YOMFPC, YOMFPD
!        YOMFPG, NAMFPG
!        YOMVV1, YOMGEM, YOMLEG
!        YOMCST

!     EXTERNALS. EGGX CORDON ECORDON TRARECA SUGENORD
!     ----------
!     Called by SUFPG.

!     AUTHOR.    RYAD EL KHATIB *METEO-FRANCE*
!     -------
!     MODIFICATIONS.
!     --------------
!        970304 ORIGINAL from previous SUFPG
!        9703   K. YESSAD: parallelisation of FULL-POS.
!        971013 R. El Khatib : Use LFPOSHOR
!               + Rotation matrix may include the division by map factor
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        981001 R. El Khatib LFPOSHOR =>LDSAME+LDPOSHOR
!        99-04-15 R. El Khatib Translation in aladin
!        00-05-31 R. El Khatib Do not use EGGX if "latlon" format
#endif
!-----------------------------------------------------------------------

IMPLICIT NONE


!     DUMMY: 
INTEGER_M, INTENT(IN)    ::  KFPRGP
LOGICAL,   INTENT(INOUT) :: LDSAME

LOGICAL, INTENT(OUT) :: LDPOSHOR
REAL_B, INTENT(OUT) :: PFPLA(KFPRGP), PFPLO(KFPRGP)
REAL_B, INTENT(OUT) :: PFPGM(KFPRGP)
REAL_B, INTENT(OUT) :: PFPNORX(KFPRGP), PFPNORY(KFPRGP)

!     LOCAL:

!     ZGELAT, ZGELAM   : real latitudes and longitudes in radians

!     ZGESLAT          : sine of the real latitudes
!     ZGESLAM, ZGECLAM : sine and cosine of the real longitudes

!     ZSLAT            : sine of the relative latitudes
!     ZSLAM, ZCLAM     : sine and cosine of the relative longitudes

!     ZX, ZY           : relative locations on LAM grid
!     ZRVLAT, ZRVLAM   : reverse computation of real latitudes and longitudes 
!                        by EGGRVS 

!     ZFPMU            : sine of latitudes on the "work" pp. sphere
!     ZFPSLO, ZFPCLO   : sine and cosine of longitudes on the "work" pp. sphere

!     ZFPNX2, ZFPNY2   : geographical compass, from the output geometry. 
!     ZFPNX1, ZFPNY1   : geographical compass, from the input geometry. 

!     ZMGELAM, ZMGELAT : dummy arrays for EGGX
!     ZMGM,            : dummy arrays for EGGX
!     ZMGENORX,ZMGENORY: dummy arrays for EGGX
!     ZWORK            : dummy array for EGGRVS

REAL_B, ALLOCATABLE :: ZGELAT(:), ZGELAM(:)
REAL_B, ALLOCATABLE :: ZGESLAT(:), ZGESLAM(:), ZGECLAM(:)
REAL_B, ALLOCATABLE :: ZSLAT(:), ZSLAM(:), ZCLAM(:)
REAL_B, ALLOCATABLE :: ZX(:), ZY(:), ZRVLAT(:), ZRVLAM(:)
REAL_B, ALLOCATABLE :: ZFPMU(:), ZFPSLO(:), ZFPCLO(:)
REAL_B, ALLOCATABLE :: ZFPNX2(:), ZFPNY2(:), ZFPNX1(:), ZFPNY1(:)
REAL_B, ALLOCATABLE :: ZMGELAM(:,:), ZMGELAT(:,:), ZMGM(:,:)
REAL_B, ALLOCATABLE :: ZMGENORX(:,:), ZMGENORY(:,:), ZWORK(:)
REAL_B, ALLOCATABLE :: ZZLA(:), ZZLO(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, IFPGUN, IFPGUX, IFPLUN, IFPLUX, IPTR,&
             &ISTTYP, ITRIV, J, JDOM, JGL, JI, JIN, &
             &JLON, JOUT

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSUBSET

!     LOCAL REAL SCALARS
REAL_B :: Z180SPI, Z2C, Z2PI, ZBETA, ZC2M1, ZC2P1,&
          &ZCAFPCLO, ZCAFPLO, ZCAFPSLA, ZCAFPSLO, ZCLACEN, &
          &ZCLOCEN, ZDELX, ZDELY, ZDLA, ZDLO, ZDUM, &
          &ZEGG, ZEPS, ZFCLACEN, ZFCLOCEN, ZFSLACEN, &
          &ZFSLOCEN, ZGEFPCLO, ZGEFPSLA, ZGEFPSLO, ZGELOCEN, &
          &ZGEMUCEN, ZLAT0, ZLATN, ZLATR, ZLATS, ZLON, &
          &ZLON0, ZLONE, ZLONR, ZLONW, ZPIS180, ZPISNL, &
          &ZRELA, ZRELO, ZSIGN, ZSLACEN, ZSLOCEN, ZUS2C


!-----------------------------------------------------------------------


!*       0. PREPARATIONS
!           ------------

Z2PI=_TWO_*RPI
ZPIS180=RPI/180._JPRB
Z180SPI=_ONE_/ZPIS180


!*       1. GEOGRAPHICAL COORDINATES, OUTPUT MAP FACTOR AND GEOGRAPHICAL 
!           COMPASS, SEEN FROM OUTPUT GEOMETRY
!           ------------------------------------------------------------

IF (CFPFMT == 'LALON') THEN

  ALLOCATE(ZFPNX2(KFPRGP))
  ALLOCATE(ZFPNY2(KFPRGP))
  ALLOCATE(ZGELAT(KFPRGP))
  ALLOCATE(ZGELAM(KFPRGP))

  IPTR = 0
  DO J = 1, NFPDOM
    RFPDX(J) = (RLONE(J)-RLONW(J))*ZPIS180/REAL(NLON(J)-1,JPRB)
    RFPDY(J) = (RLATN(J)-RLATS(J))*ZPIS180/REAL(NLAT(J)-1,JPRB)
    ZLATS = RLATS(J) * ZPIS180
    ZLONW = RLONW(J) * ZPIS180
    DO JGL = 1, NLAT(J)
      DO JLON = 1, NLON(J)
        IPTR=IPTR+1
        ZGELAM(IPTR) = ZLONW+MOD(REAL(JLON-1,JPRB)*RFPDX(J),Z2PI)
        IF (ZGELAM(IPTR) >= Z2PI) THEN
          ZGELAM(IPTR)=ZGELAM(IPTR)-Z2PI
        ENDIF
        ZGELAT(IPTR) = ZLATS+REAL(JGL-1,JPRB)*RFPDY(J)
      ENDDO
    ENDDO
  ENDDO
  PFPGM (:) = _ONE_
  ZFPNX2(:) = _ZERO_
  ZFPNY2(:) = _ONE_

ELSEIF (CFPFMT == 'LELAM'.OR.(CFPFMT == 'MODEL'.AND.LELAM)) THEN

  ALLOCATE(ZFPNX2(KFPRGP))
  ALLOCATE(ZFPNY2(KFPRGP))
  ALLOCATE(ZGELAT(KFPRGP))
  ALLOCATE(ZGELAM(KFPRGP))

  IPTR = 1
  DO J = 1, NFPDOM
    ZLATN = RLATN(J) * ZPIS180
    ZLATS = RLATS(J) * ZPIS180
    ZLONE = RLONE(J) * ZPIS180
    ZLONW = RLONW(J) * ZPIS180
    ZLONR = FPLONR * ZPIS180
    ZLATR = FPLATR * ZPIS180
    ZLON0 = FPLON0 * ZPIS180
    ZLAT0 = FPLAT0 * ZPIS180
    ZBETA = FPBETA * ZPIS180
    IFPLUN=NFPLUN
    IFPLUX=NFPLUX
    IFPGUN=NFPGUN
    IFPGUX=NFPGUX
    CALL EGGX(RPI,RA,NFPROTEQ,ZLONR,ZLATR,ZBETA,ZLONW,ZLATS,&
     &ZLONE,ZLATN,ZLON0,ZLAT0,FPRPK,NULOUT,NFPSOTRP,NFPGIV0,&
     &ZGELAM(IPTR),ZGELAT(IPTR),PFPGM(IPTR),ZFPNX2(IPTR),&
     &ZFPNY2(IPTR),IFPLUN,IFPLUX,IFPGUN,IFPGUX,IFPLUN,IFPLUX,&
     &IFPGUN,IFPGUX,RFPDX(J),RFPDY(J))
    IF (NFPTTYP == 2) THEN
!     Translate
      CALL SUFPMOVE(FPMUCEN,FPLOCEN,ZGELAM(IPTR),ZGELAT(IPTR),IFPLUX,IFPGUX)
    ENDIF
    IF (FPRPK >= _ZERO_) THEN
      RLATN(J) = ZLATN * Z180SPI    !  Overwrite the coordinates
      RLATS(J) = ZLATS * Z180SPI    !  of corners because
      RLONE(J) = ZLONE * Z180SPI    !  they might have been modified
      RLONW(J) = ZLONW * Z180SPI    !  by EGGX
      IF (RLONE(J) < RLONW(J)) THEN
        RLONW(J)=RLONW(J)-360._JPRB
      ENDIF
    ENDIF
    IF (LFPMAP) THEN
      RFPDX(J)=FPLX/REAL(NLON(J),JPRB)
      RFPDY(J)=FPLY/REAL(NLAT(J),JPRB)
    ENDIF
    IPTR = IPTR + (IFPLUX-IFPLUN+1)*(IFPGUX-IFPGUN+1)
  ENDDO
  DO J = 1, IPTR-1
    ZGELAM(J) = MOD(ZGELAM(J),Z2PI)
  ENDDO

ELSEIF (CFPFMT == 'GAUSS') THEN

  ALLOCATE(ZFPNX2(KFPRGP))
  ALLOCATE(ZFPNY2(KFPRGP))
  ALLOCATE(ZGESLAT(KFPRGP))
  ALLOCATE(ZGESLAM(KFPRGP))
  ALLOCATE(ZGECLAM(KFPRGP))
  ALLOCATE(ZFPMU(KFPRGP))
  ALLOCATE(ZFPSLO(KFPRGP))
  ALLOCATE(ZFPCLO(KFPRGP))

  Z2C = _TWO_* FPSTRET
  ZUS2C = _ONE_/ Z2C
  ZC2M1 = FPSTRET * FPSTRET - _ONE_
  ZC2P1 = FPSTRET * FPSTRET + _ONE_
  IPTR = 0
  DO JGL = 1,NLAT(1)
    ZPISNL = Z2PI / NFPRGRI(JGL)
    DO JLON = 1, NFPRGRI(JGL)
      IPTR = IPTR+1
      ZFPMU(IPTR)=RFPMU(JGL)
      PFPGM(IPTR)=(ZC2P1 + ZC2M1*ZFPMU(IPTR)) * ZUS2C
      ZLON=REAL(JLON-1,JPRB)
      ZFPSLO(IPTR) = SIN(ZPISNL * ZLON)
      ZFPCLO(IPTR) = COS(ZPISNL * ZLON)
    ENDDO
  ENDDO

  ZFSLACEN = FPMUCEN
  ZFCLACEN = SQRT(_ONE_ - ZFSLACEN*ZFSLACEN)
  ZFCLOCEN = COS(FPLOCEN)
  ZFSLOCEN = SIN(FPLOCEN)
  CALL TRACARE(ZFPMU,ZFPSLO,ZFPCLO,ZGESLAT,ZGESLAM,ZGECLAM,KFPRGP,&
   &ZFSLACEN,ZFCLACEN,ZFSLOCEN,ZFCLOCEN,FPSTRET,&
   &NFPTTYP)

  CALL SUGENORD(NFPTTYP,KFPRGP,FPSTRET,FPMUCEN,FPLOCEN,&
   &ZFPMU,ZFPSLO,ZFPCLO,ZFPNX2,ZFPNY2)

ELSEIF (CFPFMT == 'MODEL'.AND..NOT.LELAM) THEN

  ZUS2C = _HALF_ / FPSTRET
  ZC2M1 = FPSTRET * FPSTRET - _ONE_
  ZC2P1 = FPSTRET * FPSTRET + _ONE_

  IPTR = 0
  DO JGL = 1,NLAT(1)
    DO JLON = 1, NFPRGRI(JGL)
      IPTR = IPTR+1
      PFPGM(IPTR)=(ZC2P1 + ZC2M1*RFPMU(JGL)) * ZUS2C
    ENDDO
  ENDDO

ENDIF


!*       2. INTERFACE
!           ---------

IF ((CFPFMT == 'LALON'.OR.CFPFMT == 'LELAM').AND..NOT.LELAM) THEN

  ALLOCATE(ZGESLAT(KFPRGP))
  ALLOCATE(ZGESLAM(KFPRGP))
  ALLOCATE(ZGECLAM(KFPRGP))

  DO J = 1, KFPRGP
    ZGESLAT(J) = SIN(ZGELAT(J))
    ZGESLAM(J) = SIN(ZGELAM(J))
    ZGECLAM(J) = COS(ZGELAM(J))
  ENDDO

ELSEIF (CFPFMT == 'GAUSS'.AND.LELAM) THEN

  ALLOCATE(ZGELAT(KFPRGP))
  ALLOCATE(ZGELAM(KFPRGP))

  DO J = 1, KFPRGP
    ZGELAT(J) = ASIN(MAX(-_ONE_,MIN(_ONE_,ZGESLAT(J))))
    ZGELAM(J) = MOD( ACOS(MAX(-_ONE_,MIN(_ONE_,ZGECLAM(J))))&
     &*SIGN(_ONE_,ZGESLAM(J))&
     &- Z2PI*MIN(_ZERO_,SIGN(_ONE_,ZGESLAM(J))), Z2PI)
  ENDDO

  DEALLOCATE(ZGESLAT)
  DEALLOCATE(ZGESLAM)
  DEALLOCATE(ZGECLAM)

ELSEIF (CFPFMT == 'GAUSS'.AND..NOT.LELAM) THEN

  ALLOCATE(ZGELAT(KFPRGP))
  ALLOCATE(ZGELAM(KFPRGP))

  DO J = 1, KFPRGP

    ZGELAT(J) = ASIN(MAX(-_ONE_,MIN(_ONE_,ZGESLAT(J))))
    ZGELAM(J) = MOD( ACOS(MAX(-_ONE_,MIN(_ONE_,ZGECLAM(J))))&
     &*SIGN(_ONE_,ZGESLAM(J))&
     &- Z2PI*MIN(_ZERO_,SIGN(_ONE_,ZGESLAM(J))), Z2PI)
  ENDDO

ENDIF


!*       3. RELATIVE OUTPUT COORDINATES AND GEOGRAPHICAL COMPASS, 
!           SEEN FROM INPUT GEOMETRY
!           -----------------------------------------------------

!       3.1 LIMITED AREA CASE

IF (LELAM.AND..NOT.LDSAME) THEN

  IF (LMAP) THEN

!         3.1.1 Set up model geometry 
!               (fill YEMGGCM to enable the use of EGGDIR/EGGRVS ; 
!               correct dimensionning is not necessary)

    ALLOCATE(ZMGELAM(0:NDLSUR,NDGSAG:NDGENG))
    ALLOCATE(ZMGELAT(0:NDLSUR,NDGSAG:NDGENG))
    ALLOCATE(ZMGM(0:NDLSUR,NDGSAG:NDGENG))
    ALLOCATE(ZMGENORX(0:NDLSUR,NDGSAG:NDGENG))
    ALLOCATE(ZMGENORY(0:NDLSUR,NDGSAG:NDGENG))
    CALL EGGX(RPI,RA,NROTEQ,ELONR,ELATR,EBETA,ELON1,ELAT1,ELON2,&
     &ELAT2,ELON0,ELAT0,ERPK,NULOUT,NSOTRP,NGIV0,ZMGELAM,ZMGELAT,&
     &ZMGM,ZMGENORX,ZMGENORY,0,NDLSUR,NDGSAG,NDGENG,NDLUN,NDLUX,&
     &NDGUN,NDGUX,ZDELX,ZDELY)
    DEALLOCATE(ZMGELAM)
    DEALLOCATE(ZMGELAT)
    DEALLOCATE(ZMGM)
    DEALLOCATE(ZMGENORX)
    DEALLOCATE(ZMGENORY)

!         3.1.2 Compute relative locations of output grid points

    ZEGG=EPSILON(_ONE_)*100000._JPRB    ! large tolerance  for EGGX !!
    ALLOCATE(ZX(KFPRGP))
    ALLOCATE(ZY(KFPRGP))
    ZX=ZGELAM
    ZY=ZGELAT
    CALL EGGDIR(RPI,RA,EDELX,EDELY,KFPRGP,1,KFPRGP,NULOUT,ZX,ZY)
    PFPLA=ZY
    IF (LRPLANE) THEN
      PFPLO=ZX
    ELSE
      DO J=1,KFPRGP
        PFPLO(J)=MOD(ZX(J)+Z2PI,Z2PI)&
         &*MAX(_ZERO_,SIGN(_ONE_,ABS(MOD(ZX(J)+Z2PI,Z2PI)-Z2PI)-ZEGG))
      ENDDO
    ENDIF

!         3.1.3 Geographical compass, seen from input geometry 

    ALLOCATE(ZRVLAT(KFPRGP))
    ALLOCATE(ZRVLAM(KFPRGP))
    ALLOCATE(ZFPNX1(KFPRGP))
    ALLOCATE(ZFPNY1(KFPRGP))
    ALLOCATE(ZWORK(KFPRGP))
    ZRVLAM=ZX
    ZRVLAT=ZY
    CALL EGGRVS(RPI,RA,EDELX,EDELY,KFPRGP,1,KFPRGP,NULOUT,&
     &ZRVLAM,ZRVLAT,ZWORK,ZFPNX1,ZFPNY1)

!         3.1.4 Final rotation

    DO J = 1, KFPRGP
      PFPNORX(J)=-ZFPNX1(J)*ZFPNY2(J)+ZFPNY1(J)*ZFPNX2(J)
      PFPNORY(J)=ZFPNY1(J)*ZFPNY2(J)+ZFPNX1(J)*ZFPNX2(J)
    ENDDO

    DEALLOCATE(ZX)
    DEALLOCATE(ZY)
    DEALLOCATE(ZRVLAT)
    DEALLOCATE(ZRVLAM)
    DEALLOCATE(ZFPNX1)
    DEALLOCATE(ZFPNY1)
    DEALLOCATE(ZWORK)
    DEALLOCATE(ZFPNX2)
    DEALLOCATE(ZFPNY2)

  ELSE

    IPTR=0
    DO JDOM = 1, NFPDOM
      DO JGL = NFPGUN, NFPGUX
        DO JLON = NFPLUN, NFPLUX
          IPTR=IPTR+1
          PFPLO(IPTR) = REAL(JLON-NFPLUN,JPRB)*RFPDX(JDOM)
          PFPLA(IPTR) = REAL(JGL-NFPGUN,JPRB)*RFPDY(JDOM)
        ENDDO
      ENDDO
    ENDDO
    PFPNORX(:)=ZFPNX2(:)
    PFPNORY(:)=ZFPNY2(:)

  ENDIF

!       3.2 GLOBAL CASE

ELSEIF (.NOT.LELAM.AND..NOT.LDSAME) THEN

!       3.2.1 Relative output coordinates

  ALLOCATE(ZSLAT(KFPRGP))
  ALLOCATE(ZSLAM(KFPRGP))
  ALLOCATE(ZCLAM(KFPRGP))

  ZSLACEN =  RMUCEN
  ZCLACEN = SQRT(_ONE_-RMUCEN*RMUCEN)
  ZCLOCEN = COS(RLOCEN)
  ZSLOCEN = SIN(RLOCEN)
  CALL TRARECA(ZSLAT,ZSLAM,ZCLAM,ZGESLAT,ZGESLAM,ZGECLAM,KFPRGP,&
   &ZSLACEN,ZCLACEN,ZSLOCEN,ZCLOCEN,RSTRET,NSTTYP)

  DEALLOCATE(ZGESLAT)
  DEALLOCATE(ZGESLAM)
  DEALLOCATE(ZGECLAM)

!       3.2.2 Direction of North, seen from input geometry

  ALLOCATE(ZFPNX1(KFPRGP))
  ALLOCATE(ZFPNY1(KFPRGP))

  CALL SUGENORD(NSTTYP,KFPRGP,RSTRET,RMUCEN,RLOCEN,&
   &ZSLAT,ZSLAM,ZCLAM,ZFPNX1,ZFPNY1)

!       3.2.3 Interface to output arrays

  DO J = 1, KFPRGP
    PFPLA(J) = ASIN(MAX(-_ONE_,MIN(_ONE_,ZSLAT(J))))
    PFPLO(J) = ACOS(MAX(-_ONE_,MIN(_ONE_,ZCLAM(J))))*SIGN(_ONE_,ZSLAM(J))&
     &- Z2PI*MIN(_ZERO_,SIGN(_ONE_,ZSLAM(J)))
    PFPNORX(J)=-ZFPNX1(J)*ZFPNY2(J)+ZFPNY1(J)*ZFPNX2(J)
    PFPNORY(J)=ZFPNY1(J)*ZFPNY2(J)+ZFPNX1(J)*ZFPNX2(J)
  ENDDO

  DEALLOCATE(ZFPNX1)
  DEALLOCATE(ZFPNY1)
  DEALLOCATE(ZFPNX2)
  DEALLOCATE(ZFPNY2)

!       3.3 NO ACTUAL INTERPOLATIONS

ELSE

  IF (LELAM) THEN
    IPTR=0
    DO JGL = NFPGUN, NFPGUX
      DO JLON = NFPLUN, NFPLUX
        IPTR=IPTR+1
        PFPLO(IPTR) = REAL(JLON-NFPLUN,JPRB)*EDELX
        PFPLA(IPTR) = REAL(JGL-NFPGUN,JPRB)*EDELY
      ENDDO
    ENDDO
  ELSE
    IPTR=0
    DO JGL = 1,NLAT(1)
      ZPISNL = Z2PI / NFPRGRI(JGL)
      DO JLON = 1, NFPRGRI(JGL)
        IPTR = IPTR+1
        PFPLA(IPTR)=ASIN(MAX(-_ONE_,MIN(_ONE_,RFPMU(JGL))))
        ZLON=REAL(JLON-1,JPRB)
        PFPLO(IPTR) = ZPISNL * ZLON
      ENDDO
    ENDDO
  ENDIF

  DO J = 1, KFPRGP
    PFPNORX(J) = _ZERO_
    PFPNORY(J) = _ONE_
  ENDDO

ENDIF


!*       4. OUTPUT POINTS AT GEOGRAPHICAL POLES
!           -----------------------------------

IF (.NOT.LDSAME) THEN

!       Here it is considered for the time being that LALON grid cannot 
!       be a rotated grid
  ITRIV=0
  IERR=0
  ZEPS=EPSILON(_ONE_)*10._JPRB
  IF (CFPFMT == 'GAUSS'.AND.NFPTTYP == 2) THEN
    ZGEMUCEN=FPMUCEN
    ZGELOCEN=FPLOCEN
  ELSE
    ZGEMUCEN=1._JPRB
    ZGELOCEN=0._JPRB
  ENDIF
  IF (.NOT.LELAM) THEN
    IF (CFPFMT == 'LALON') THEN
      IF (NSTTYP == 1) THEN
!             Trivial : poles are the sames
        ITRIV=1
      ELSE
!             Direct computation : poles are distincts
        ITRIV=2
        ZGEMUCEN=1._JPRB
        ZGELOCEN=0._JPRB
      ENDIF
    ELSEIF (CFPFMT == 'GAUSS') THEN
      IF (NSTTYP /= NFPTTYP) THEN
!             Direct computation : poles are distincts
        ITRIV=2
      ELSEIF (NSTTYP == 1.AND.NFPTTYP == 1) THEN
!             Trivial : poles are the sames
        ITRIV=1
      ELSE
        IF (ABS(FPMUCEN-RMUCEN) <= ZEPS  .AND.&
         &ABS(FPLOCEN-RLOCEN) <= ZEPS       ) THEN
!               Trivial : poles are the sames
          ITRIV=1
        ELSE
!               Direct computation : poles are distincts
          ITRIV=2
        ENDIF
      ENDIF
    ELSE
      IERR=1
    ENDIF
  ELSEIF (LELAM.AND..NOT.LRPLANE) THEN
    IF (CFPFMT == 'LALON') THEN
      IF (NROTEQ == 0) THEN
!             Trivial : poles are the sames
        ITRIV=1
      ELSE
!             Direct computation from EGGX formulations : poles are distincts
        ITRIV=3
      ENDIF
    ELSEIF (CFPFMT == 'GAUSS') THEN
      IF (NROTEQ == 0.AND.NFPTTYP == 1) THEN
!             Trivial : poles are the sames
        ITRIV=1
      ELSEIF (NROTEQ == 0.AND.NFPTTYP == 2) THEN
!             Direct computation from EGGX formulations : poles are distincts
        ITRIV=3
      ELSEIF (NROTEQ == 1.AND.NFPTTYP == 1) THEN
!             Direct computation from EGGX formulations : poles are distincts
        ITRIV=3
      ELSE
!             Direct computation from EGGX formulations possible only if poles 
!             are distincts
        CALL ABOR1(' SUFPG2: ITRIV == 3 NOT YET CODED')
      ENDIF
    ELSE
      IERR=1
    ENDIF
  ELSE
    IF (CFPFMT == 'GAUSS'.AND.NFPTTYP == 2) THEN
      IERR=1
    ENDIF
  ENDIF

  DO JI=1, KFPRGP
    IF (ABS(COS(ZGELAT(JI))) < ZEPS) THEN

      IF (IERR == 1) THEN
!             No way out !
        WRITE(NULOUT,*) 'AN OUTPUT POINT AT A GEOGRAPHICAL POLE !'
        WRITE(NULOUT,*) 'THIS MAKES WIND TO BE UNCOMPUTABLE '
        WRITE(NULOUT,*) 'CHANGE THE GEOMETRY TO AVOID SUCH A'
        WRITE(NULOUT,*) 'SINGULAR POINT'
        CALL ABOR1(' SUFPG2: AN OUTPUT POINT AT A GEOGRAPHICAL POLE')
      ELSE
        IF (ITRIV == 1) THEN
!                 Trivial case
          PFPNORX(JI) = _ZERO_
          PFPNORY(JI) = _ONE_
        ELSEIF (ITRIV == 2) THEN
!               Exact computation at poles 
          IF (ABS(ABS(SIN(ZGELAT(JI)))-ZGEMUCEN) < ZEPS) THEN
!                 The point is at a pole of its grid
            ZSIGN=SIGN(_ONE_,SIN(ZGELAT(JI)))
            IF (CFPFMT == 'LALON') THEN
              PFPNORX(JI) = - SIN(ZGELAM(JI))
              PFPNORY(JI) = - COS(ZGELAM(JI))*ZSIGN
            ELSE
!                   Lobatto grid                  
              PFPNORX(JI) = - ZFPSLO(JI)
              PFPNORY(JI) = - ZFPCLO(JI)*ZSIGN
            ENDIF
          ELSE
!                 general case
            ZGEFPSLA=ZGEMUCEN
            ZGEFPSLO=SIN(ZGELOCEN)
            ZGEFPCLO=COS(ZGELOCEN)
            ZSLACEN =  RMUCEN
            ZCLACEN = SQRT(_ONE_-RMUCEN*RMUCEN)
            ZCLOCEN = COS(RLOCEN)
            ZSLOCEN = SIN(RLOCEN)
            CALL TRARECA(ZCAFPSLA,ZCAFPSLO,ZCAFPCLO,ZGEFPSLA,&
             &ZGEFPSLO,ZGEFPCLO,1,ZSLACEN,ZCLACEN,&
             &ZSLOCEN,ZCLOCEN,RSTRET,NSTTYP)
            ZCAFPLO= ACOS(MAX(-_ONE_,MIN(_ONE_,ZCAFPCLO)))&
             &*SIGN(_ONE_,ZCAFPSLO) &
             &- Z2PI*MIN(_ZERO_,SIGN(_ONE_,ZCAFPSLO))
            ISTTYP=3
            CALL SUGENORD(ISTTYP,1,ZDUM,ZCAFPSLA,ZCAFPLO,&
             &ZSLAT(JI),ZSLAM(JI),ZCLAM(JI),&
             &PFPNORX(JI),PFPNORY(JI))
          ENDIF
        ELSEIF (ITRIV == 3) THEN
!               Exact computation at poles 
          CALL ABOR1(' SUFPG2: ITRIV == 3 NOT YET CODED')
        ENDIF
      ENDIF

    ENDIF
  ENDDO

ENDIF

IF (ALLOCATED(ZGELAT)) DEALLOCATE(ZGELAT)
IF (ALLOCATED(ZGELAM)) DEALLOCATE(ZGELAM)
IF (ALLOCATED(ZFPSLO)) DEALLOCATE(ZFPSLO)
IF (ALLOCATED(ZFPCLO)) DEALLOCATE(ZFPCLO)
IF (ALLOCATED(ZSLAT))  DEALLOCATE(ZSLAT)
IF (ALLOCATED(ZSLAM))  DEALLOCATE(ZSLAM)
IF (ALLOCATED(ZCLAM))  DEALLOCATE(ZCLAM)
IF (ALLOCATED(ZFPNX1))  DEALLOCATE(ZFPNX1)
IF (ALLOCATED(ZFPNY1))  DEALLOCATE(ZFPNY1)
IF (ALLOCATED(ZFPNX2))  DEALLOCATE(ZFPNX2)
IF (ALLOCATED(ZFPNY2))  DEALLOCATE(ZFPNY2)


!*       5. COMPOSE ROTATION AND OUTPUT MAP FACTOR IF GAUSSIAN GRID IN OUTPUT
!           -----------------------------------------------------------------

IF((CFPFMT == 'GAUSS').OR.(CFPFMT == 'MODEL'.AND..NOT.LELAM))THEN
  DO J = 1, KFPRGP
    PFPNORX(J)=PFPNORX(J)/PFPGM(J)
    PFPNORY(J)=PFPNORY(J)/PFPGM(J)
  ENDDO
ENDIF

!*       6. COMPUTE LDPOSHOR
!           ----------------         

IF (.NOT.LDSAME) THEN
!       Check if the output grid is a sub-set of the input grid
  LLSUBSET=.TRUE.
  ZEPS=1.E-4_JPRB
  IPTR=0
  ALLOCATE(ZZLA(NGPTOTG))
  ALLOCATE(ZZLO(NGPTOTG))
  IF (LELAM) THEN
    ZRELA=_ONE_/EDELY
    ZRELO=_ONE_/EDELX
    DO JGL = NDGUN, NDGUX
      DO JLON = NDLUN, NDLUX
        IPTR=IPTR+1
        ZZLO(IPTR) = REAL(JLON-NDLUN,JPRB)*EDELX
        ZZLA(IPTR) = REAL(JGL-NDGUN,JPRB)*EDELY
      ENDDO
    ENDDO
  ELSE
    ZRELA=_ONE_/RPI
    ZRELO=_ONE_/Z2PI
    DO JGL = 1,NDGLG
      ZPISNL = Z2PI / NLOENG(JGL)
      DO JLON = 1, NLOENG(JGL)
        IPTR = IPTR+1
        ZZLA(IPTR)=ASIN(MAX(-_ONE_,MIN(_ONE_,RMU(JGL))))
        ZLON=REAL(JLON-1,JPRB)
        ZZLO(IPTR) = ZPISNL * ZLON
      ENDDO
    ENDDO
  ENDIF
  DO JOUT=1,KFPRGP
    ZDLA=_TWO_*ZEPS
    ZDLO=_TWO_*ZEPS
    DO JIN=1,IPTR
      ZDLA=MIN(ZDLA,(ABS(PFPLA(JOUT)-ZZLA(JIN)))*ZRELA)
      ZDLO=MIN(ZDLO,(ABS(PFPLO(JOUT)-ZZLO(JIN)))*ZRELO)
    ENDDO
    IF (ZDLA > ZEPS.OR.ZDLO > ZEPS) THEN
      LLSUBSET=.FALSE.
      EXIT
    ENDIF
  ENDDO
  DEALLOCATE(ZZLA)
  DEALLOCATE(ZZLO)
  IF (LLSUBSET) THEN
    WRITE(NULOUT,*) 'THE OUTPUT GRID IS A SUB-SET OF THE INPUT ONE'
  ENDIF
ELSE
  LLSUBSET=.FALSE.
ENDIF

LDPOSHOR=.NOT.(LDSAME.OR.LLSUBSET)

!-----------------------------------------------------------------------
RETURN
END SUBROUTINE SUFPG2
