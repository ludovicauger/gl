SUBROUTINE SUFPG(YDGEOMETRY,CDFPFMT,CDFPDOM)

!**** *SUFPG*  - INITIALIZE OUTPUT GEOMETRY PARAMETRES (Full-POS)

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMFPG AND CHECKS IT.

!**   INTERFACE. *CALL* *SUFPG*
!     ----------

!        EXPLICIT ARGUMENTS :
!        ------------------
!           CDFPFMT : output grid format
!           CDFPDOM : names of the output domains

!        IMPLICIT ARGUMENTS
!        ------------------
!        PARDIM, YOMDIM
!        PARFPOS
!        YOMFPC, YOMFPD
!        YOMFPG, NAMFPG
!        YOMGEM, YOMLEG
!        YOMCST

!     EXTERNALS.
!     ----------

!     AUTHOR.    RYAD EL KHATIB *METEO-FRANCE*
!     -------
!        970304 ORIGINAL from previous SUFPG+SUEFPG

!     MODIFICATIONS.
!     --------------
!      M. Janousek : 01-04-13 New domain and projection definition
!      R. El Khatib : 01-08-07 Pruning options + LLESAME
!      R. El Khatib : 03-08-25 gfl
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      JD. Gril     : 05-02-08 Initialization of LFPMRT
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      K.Yessad (Nov 2008): rename arp/SUGAW into arp/SUGAWA.
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!      R. El Khatib : 26-Jul-2012 computation of linear grid and gaussian
!                     latitudes moved to SUFPGAUSS + fusion with SUFPG1
!      R. El Khatib : 31-Jul-2012 LLSAME replaced by (LFPNEWGRID,LFPNEWSPEC)
!      R. El Khatib : 22-Aug-2012 LHPOS
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      R. El Khatib 27-Jan-2015 Change default value of NFPDISTRIB
!      R. El Khatib 17-Aug-2016 Bugfix for LIOLEVG
!      R. El Khatib 15-Sep-2016 NFPFFTW
!      R. El Khatib 29-Mar-2017 Split => sufpg + sufpg1

!-----------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE PARFPOS  , ONLY : JPOSLE
USE YOMCT0   , ONLY : LECMWF   ,LELAM    ,LARPEGEF
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RDELX    ,RDELY
USE YOMFPG   , ONLY :  NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,&
 & NFPLEV   ,NFPHTYP  ,NFPTTYP  ,NMFPMAX  ,FPMUCEN  ,FPLOCEN  ,&
 & FPSTRET  ,FPLON0   ,FPLAT0   ,FPRPK    ,FPNLGINC, &
 & LFPMRT   ,NFPDISTRIB,NFPFFTW ,LFPMAP
USE YOMVERT  , ONLY : VP00
USE YOMCST   , ONLY : RPI

!-----------------------------------------------------------------------

IMPLICIT NONE

!-----------------------------------------------------------------------

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: CDFPFMT
CHARACTER(LEN=*),   INTENT(IN), OPTIONAL :: CDFPDOM(:)

INTEGER(KIND=JPIM) :: J, JGL, JLEV
REAL(KIND=JPRB) :: Z1, Z2, ZEPS, ZNFMAX, ZRDTODG

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "sudefo_vv1.intfb.h"
#include "posnam.intfb.h"

#include "abor1.intfb.h"
!-----------------------------------------------------------------------

#include "namfpg.nam.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPG',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
  & YDVAB=>YDGEOMETRY%YRVAB, YDEGEO=>YDGEOMETRY%YREGEO)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDGUXG=>YDDIM%NDGUXG, NDLON=>YDDIM%NDLON, &
 & NDLUXG=>YDDIM%NDLUXG, NMSMAX=>YDDIM%NMSMAX, NSMAX=>YDDIM%NSMAX, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & EDELX=>YDEGEO%EDELX, EDELY=>YDEGEO%EDELY, ELAT0=>YDEGEO%ELAT0, &
 & ELATC=>YDEGEO%ELATC, ELON0=>YDEGEO%ELON0, ELONC=>YDEGEO%ELONC, &
 & ELX=>YDEGEO%ELX, ELY=>YDEGEO%ELY, ERPK=>YDEGEO%ERPK, LMAP=>YDEGEO%LMAP, &
 & LMRT=>YDEGEO%LMRT, &
 & NHTYP=>YDGEM%NHTYP, NLOENG=>YDGEM%NLOENG, NSTTYP=>YDGEM%NSTTYP, &
 & RLOCEN=>YDGEM%RLOCEN, RMUCEN=>YDGEM%RMUCEN, RSTRET=>YDGEM%RSTRET)

!-----------------------------------------------------------------------

!*       1. SET DEFAULT VALUES
!           -------------------

NFPLEV = NFLEVG
DO JLEV = 0,NFLEVG
  FPVALH(JLEV) = YDVAB%VAH(JLEV)
  FPVBH (JLEV) = YDVAB%VBH(JLEV)
ENDDO

IF (PRESENT(CDFPDOM) .AND. PRESENT(CDFPFMT)) THEN

NFPDISTRIB=1
IF (LARPEGEF) THEN
  NFPFFTW(:)=0
ELSE
  NFPFFTW(:)=1
ENDIF

ZEPS = EPSILON(1.0_JPRB)*10000._JPRB
ZRDTODG=180._JPRB/RPI

IF (.NOT.LELAM) THEN
  LFPMAP=.TRUE.
  IF (CDFPFMT == 'GAUSS') THEN

    FPSTRET = RSTRET
    NFPTTYP = NSTTYP
    FPMUCEN = RMUCEN
    FPLOCEN = RLOCEN
    IF (NLAT(1) == NDGLG) THEN
      NFPHTYP = NHTYP
      DO JGL = 1,NDGLG
        NFPRGRI(JGL) = NLOENG(JGL)
      ENDDO
    ELSE
      NFPHTYP = 0
      DO JGL = 1,NLAT(1)
        NFPRGRI(JGL) = NLON(1)
      ENDDO
    ENDIF

    NFPMAX(1) = NSMAX
    NMFPMAX   = 1

    FPLON0 = 0._JPRB
    FPLAT0 = 0._JPRB
    LFPMRT=.FALSE.
    FPRPK = -9._JPRB

  ELSEIF (CDFPFMT == 'LALON') THEN

    FPSTRET = 1._JPRB
    NFPTTYP = 1
    FPMUCEN = 1._JPRB
    FPLOCEN = 0._JPRB
    NFPHTYP = 0

    DO J = 1, SIZE(CDFPDOM)
      Z1=(360._JPRB*REAL(NLON(J),JPRB)/MAX(RDELX(J)*REAL(NLON(J)-1,JPRB),ZEPS)-1.0_JPRB)/3._JPRB
      Z2=(360._JPRB*REAL(NLAT(J),JPRB)/MAX(RDELY(J)*REAL(NLAT(J)-1,JPRB),ZEPS)-1.0_JPRB)/3._JPRB
      ZNFMAX=MIN(Z1,Z2)
      NFPMAX(J)=INT(ZNFMAX)
    ENDDO
    NMFPMAX = 1

    FPLON0 = 0._JPRB
    FPLAT0 = 0._JPRB
    LFPMRT=.FALSE.
    FPRPK = -9._JPRB

  ELSEIF (CDFPFMT == 'LELAM') THEN

    FPSTRET = 1._JPRB
    NFPTTYP = 1
    FPMUCEN = 1._JPRB
    FPLOCEN = 0._JPRB
    NFPHTYP = 0
    DO JGL = 1,NLAT(1)
      NFPRGRI(JGL) = NLON(1)
    ENDDO

    Z1=(REAL(NLAT(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
    Z2=(REAL(NLON(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
    NFPMAX(1) = INT(Z1)
    NMFPMAX   = INT(Z2)

    IF     (CDFPDOM(1) == 'BELG') THEN
      LFPMRT=.FALSE.
      FPLON0= 2.57831001_JPRB
      FPLAT0= 46.46884918_JPRB
    ELSEIF (CDFPDOM(1) == 'SLOV') THEN
      LFPMRT=.FALSE.
      FPLON0= 17.0_JPRB
      FPLAT0= 46.24470064_JPRB
    ELSEIF (CDFPDOM(1) == 'MARO') THEN
      LFPMRT=.FALSE.
      FPLON0= -7.00000000000002_JPRB
      FPLAT0= 31.56059436_JPRB
    ELSEIF (CDFPDOM(1) == 'OPMA') THEN
      LFPMRT=.FALSE.
      FPLON0= -7.00000000000002_JPRB
      FPLAT0= 31.56059436_JPRB
    ELSEIF (CDFPDOM(1) == 'LACE12') THEN
      LFPMRT=.FALSE.
      FPLON0= 17.0_JPRB
      FPLAT0= 46.24470064_JPRB
    ELSEIF (CDFPDOM(1) == 'LACE14') THEN
      LFPMRT=.FALSE.
      FPLON0= 17.0_JPRB
      FPLAT0= 46.24470064_JPRB
    ELSEIF (CDFPDOM(1) == 'LACE20') THEN
      LFPMRT=.FALSE.
      FPLON0= 17.0_JPRB
      FPLAT0= 46.24470064_JPRB
    ELSEIF (CDFPDOM(1) == 'ROUM') THEN
      LFPMRT=.FALSE.
      FPLON0= 25.0_JPRB
      FPLAT0= 44.77301983_JPRB
    ELSEIF (CDFPDOM(1) == 'FRAN') THEN
      LFPMRT=.FALSE.
      FPLON0= 2.57831001_JPRB
      FPLAT0= 46.46884918_JPRB
    ELSE
!           Old domain ALADIN-FRANCE
      LFPMRT=.FALSE.
      FPLON0= 2.57831001_JPRB
      FPLAT0= 46.46884918_JPRB
    ENDIF

  ENDIF
ELSE
  LFPMAP=LMAP
  IF (CDFPFMT == 'LALON') THEN

    FPSTRET = 1._JPRB
    NFPTTYP = 1
    FPMUCEN = SIN(ELAT0)
    FPLOCEN = ELON0
    NFPHTYP = 0

    DO J = 1, SIZE(CDFPDOM)
      Z1=(REAL(NLAT(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      Z2=(REAL(NLON(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      ZNFMAX=MIN(Z1,Z2)
      NFPMAX(J) = INT(ZNFMAX)
    ENDDO
    NMFPMAX = 1

    FPLON0=ELON0*ZRDTODG
    FPLAT0=ELAT0*ZRDTODG
    LFPMRT=.FALSE.

  ELSE

    FPSTRET = 1._JPRB
    NFPTTYP = 1
    FPMUCEN = SIN(ELAT0)
    FPLOCEN = ELON0
    NFPHTYP = 0
    DO JGL = 1,NLAT(1)
      NFPRGRI(JGL) = NLON(1)
    ENDDO

    Z1=(REAL(NLAT(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
    Z2=(REAL(NLON(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
    IF (CDFPFMT=='MODEL') THEN
      NFPMAX(1) = NSMAX
      NMFPMAX   = NMSMAX
    ELSE
      NFPMAX(1) = INT(Z1)
      NMFPMAX   = INT(Z2)
    ENDIF

    FPLON0=ELON0*ZRDTODG
    FPLAT0=ELAT0*ZRDTODG
    LFPMRT=LMRT

  ENDIF
ENDIF

ELSEIF (PRESENT(CDFPDOM) .AND. .NOT.PRESENT(CDFPFMT)) THEN
  CALL ABOR1('SUFPG : CDFPDOM AND. CDFPFMT SHOULD BE BOTH PRESENT OR ABSENT !')
ELSEIF (.NOT.PRESENT(CDFPDOM) .AND. PRESENT(CDFPFMT)) THEN
  CALL ABOR1('SUFPG : CDFPDOM AND. CDFPFMT SHOULD BE BOTH PRESENT OR ABSENT !')
ENDIF ! (PRESENT(CDFPDOM) .AND. PRESENT(CDFPFMT))

!*       2. READ NAMELIST
!           -------------

!     Read everything
CALL POSNAM(NULNAM,'NAMFPG')
READ(NULNAM,NAMFPG)

IF (NFPLEV > JPOSLE) THEN
  NFPLEV=JPOSLE
  WRITE(NULERR,*)  ' NFPLEV TRUNCATED TO JPOSLE=',JPOSLE
ENDIF

IF (NFPLEV /= NFLEVG) THEN
!       Set a default value for FPVALH,FPVBH if possible
  CALL SUDEFO_VV1(LECMWF,NFPLEV,FPVALH,FPVBH,VP00)
!       Posible modification of FPVALH,FPVBH from namelist
  CALL POSNAM(NULNAM,'NAMFPG')
  READ(NULNAM,NAMFPG)
ENDIF

IF (PRESENT(CDFPDOM) .AND. PRESENT(CDFPFMT)) THEN

  ! FPSTRET < 0 was used instead of a variable LFPMAP=.F in namelist for aladin.
  ! Now LFPMAP is in namelist, but for continuity FPSTRET < 0 sets LFPMAP=.F

  LFPMAP=FPSTRET >= 0._JPRB


  WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPG'')')
  WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,2X,I2,'')''))') (J,NFPFFTW(J), J = 1,SIZE(CDFPDOM))

ENDIF
!-----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPG',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPG
