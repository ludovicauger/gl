SUBROUTINE SUFPG(KNUMRESOL)

!**** *SUFPG*  - INITIALIZE OUTPUT GEOMETRY PARAMETRES (Full-POS)

!     PURPOSE.
!     --------
!        SETS DEFAULT VALUES, THEN READS NAMELIST NAMFPG AND CHECKS IT.

!**   INTERFACE. *CALL* *SUFPG*
!     ----------

!        EXPLICIT ARGUMENTS :
!        ------------------
!        KNUMRESOL : number of spectral transforms resolutions needed by the post-processing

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
!      Calls SUGAWA, REMARK2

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
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULERR
USE PARDIM   , ONLY : JPMXLE
USE YOMCT0   , ONLY : LECMWF   ,NPRINTLEV,LELAM    ,LOUTPUT  ,NPROC    ,NFPOS, NPRGPEW ,LFPART2
USE YOMFPCT0 , ONLY : NFPCT0
USE YOMDIM   , ONLY : NDGLG    ,NFLEVG   ,NSMAX    ,NDLON    ,NDLUXG   ,NDGUXG   ,NMSMAX  
USE YOMFPC   , ONLY : CFPFMT   ,CFPDOM   ,NRFP3S   ,NFPDOM   ,NFP3S    ,NFPCLI ,&
 & LTRACEFP ,NFPSURFEX, NFITP    ,NFITI    ,NFITH    ,NFITS   ,NFITT    ,NFITV ,LFPBOYD
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLONC    ,RLATC    ,NFPLUX   ,&
 & NFPGUX   ,RLONW    ,RLONE    ,RLATS    ,RLATN   ,RDELX    ,RDELY    ,&
 & NFPSIZEG ,NFPBWX   ,NFPBWY   ,NFPBLX   ,NFPBLY   ,NFPBUX   ,NFPBUY  ,&
 & NFPBEX, NFPBEY
USE YOMFPG   , ONLY :  NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,LFPNEWGRID,&
 & NFPLEV   ,NFPHTYP  ,NFPTTYP  ,NMFPMAX  ,FPMUCEN  ,FPLOCEN  ,LFPNEWSPEC,&
 & FPSTRET  ,FPLX     ,FPLY     ,FPLON0   ,FPLAT0   ,FPRPK    ,FPNLGINC ,&
 & LFPMAP   ,LFPMRT   ,LFPOSVER ,NFPRGPG  ,LFPEZO   ,LFPOSBUF ,NFPTRANS, &
 & NFPGRID  ,NFPDISTRIB,LHPOS
USE YOMGEM   , ONLY : YRVAB     ,NLOENG   ,NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,RSTRET
USE YOMCST   , ONLY : RPI
USE YEMGEO   , ONLY : ELON0    ,ELAT0    ,ELX      ,ELY      ,LMAP     ,&
 & EDELX    ,EDELY    ,ELONC    ,ELATC    ,LMRT     ,ERPK
USE IOSTREAM_MIX , ONLY : INI_IOSTREAM

!-----------------------------------------------------------------------

IMPLICIT NONE

!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(OUT) :: KNUMRESOL

CHARACTER (LEN = 39) :: CL
INTEGER(KIND=JPIM) :: IERR, J, JGL, JLEV, IEGP, ILON, ILAT
LOGICAL :: LLESAME
LOGICAL :: LLFPTRANS ! .TRUE. if output spectral transforms should take place
REAL(KIND=JPRB) :: Z, Z1, Z2, ZEPS, ZNFMAX, ZNFPMAX, ZRDTODG


REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "sudefo_vv1.intfb.h"
#include "posnam.intfb.h"

!-----------------------------------------------------------------------

#include "namfpg.h"

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPG',0,ZHOOK_HANDLE)

!*       1. SET DEFAULT VALUES
!           -------------------

ZEPS = EPSILON(1.0_JPRB)*10000._JPRB
ZRDTODG=180._JPRB/RPI

NFPLEV = NFLEVG
DO JLEV = 0,NFLEVG
  FPVALH(JLEV) = YRVAB%VAH(JLEV)
  FPVBH (JLEV) = YRVAB%VBH(JLEV)
ENDDO

IF (.NOT.LELAM) THEN
  IF (CFPFMT == 'GAUSS'.OR.CFPFMT == 'MODEL') THEN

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
    FPNLGINC = 1._JPRB

    NFPMAX(1) = NSMAX
    NMFPMAX   = 1

    FPLON0 = 0._JPRB
    FPLAT0 = 0._JPRB
    LFPMRT=.FALSE.
    FPRPK = -9._JPRB
    FPLX = 0._JPRB
    FPLY = 0._JPRB

  ELSEIF (CFPFMT == 'LALON') THEN

    FPSTRET = 1._JPRB
    NFPTTYP = 1
    FPMUCEN = 1._JPRB
    FPLOCEN = 0._JPRB
    NFPHTYP = 0
    FPNLGINC = 1._JPRB

    DO J = 1, NFPDOM
      Z1=(360._JPRB*REAL(NLON(J),JPRB)/MAX(RLONE(J)-RLONW(J),ZEPS)-1.0_JPRB)/ &
       & 3._JPRB  
      Z2=(360._JPRB*REAL(NLAT(J),JPRB)/MAX(RLATN(J)-RLATS(J),ZEPS)-1.0_JPRB)/ &
       & 3._JPRB  
      ZNFMAX=MIN(Z1,Z2)
      NFPMAX(J)=INT(ZNFMAX)
    ENDDO
    NMFPMAX = 1

    FPLON0 = 0._JPRB
    FPLAT0 = 0._JPRB
    LFPMRT=.FALSE.
    FPRPK = -9._JPRB
    FPLX = 0._JPRB
    FPLY = 0._JPRB

  ELSEIF (CFPFMT == 'LELAM') THEN

    FPSTRET = 1._JPRB
    NFPTTYP = 1
    FPMUCEN = 1._JPRB
    FPLOCEN = 0._JPRB
    NFPHTYP = 0
    DO JGL = 1,NLAT(1)
      NFPRGRI(JGL) = NLON(1)
    ENDDO
    FPNLGINC = 1._JPRB

    IF (LFPBOYD) THEN
      NFPMAX(1) = (NFPBUY-NFPBLY+1)/2 ! linear truncation as default
      NMFPMAX   = (NFPBUX-NFPBLX+1)/2 ! linear truncation as default
    ELSE
      Z1=(REAL(NLAT(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      Z2=(REAL(NLON(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      NFPMAX(1) = INT(Z1)
      NMFPMAX   = INT(Z2)
    ENDIF

    FPLX = RDELX(1)*REAL(NLON(1),JPRB)
    FPLY = RDELY(1)*REAL(NLAT(1),JPRB)
    IF     (CFPDOM(1) == 'BELG') THEN
      LFPMRT=.FALSE.
      FPLON0= 2.57831001_JPRB
      FPLAT0= 46.46884918_JPRB
    ELSEIF (CFPDOM(1) == 'SLOV') THEN
      LFPMRT=.FALSE.
      FPLON0= 17.0_JPRB
      FPLAT0= 46.24470064_JPRB
    ELSEIF (CFPDOM(1) == 'MARO') THEN
      LFPMRT=.FALSE.
      FPLON0= -7.00000000000002_JPRB
      FPLAT0= 31.56059436_JPRB
    ELSEIF (CFPDOM(1) == 'OPMA') THEN
      LFPMRT=.FALSE.
      FPLON0= -7.00000000000002_JPRB
      FPLAT0= 31.56059436_JPRB
    ELSEIF (CFPDOM(1) == 'LACE12') THEN
      LFPMRT=.FALSE.
      FPLON0= 17.0_JPRB
      FPLAT0= 46.24470064_JPRB
    ELSEIF (CFPDOM(1) == 'LACE14') THEN
      LFPMRT=.FALSE.
      FPLON0= 17.0_JPRB
      FPLAT0= 46.24470064_JPRB
    ELSEIF (CFPDOM(1) == 'LACE20') THEN
      LFPMRT=.FALSE.
      FPLON0= 17.0_JPRB
      FPLAT0= 46.24470064_JPRB
    ELSEIF (CFPDOM(1) == 'ROUM') THEN
      LFPMRT=.FALSE.
      FPLON0= 25.0_JPRB
      FPLAT0= 44.77301983_JPRB
    ELSEIF (CFPDOM(1) == 'FRAN') THEN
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
  IF (CFPFMT == 'LALON') THEN

    FPSTRET = 1._JPRB
    NFPTTYP = 1
    FPMUCEN = SIN(ELAT0)
    FPLOCEN = ELON0
    NFPHTYP = 0
    FPNLGINC = 1._JPRB

    DO J = 1, NFPDOM
      Z1=(REAL(NLAT(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      Z2=(REAL(NLON(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      ZNFMAX=MIN(Z1,Z2)
      NFPMAX(J) = INT(ZNFMAX)
    ENDDO
    NMFPMAX = 1

    FPLON0=ELON0*ZRDTODG
    FPLAT0=ELAT0*ZRDTODG
    LFPMRT=.FALSE.
    FPLX=ELX
    FPLY=ELY

  ELSE

    FPSTRET = 1._JPRB
    NFPTTYP = 1
    FPMUCEN = SIN(ELAT0)
    FPLOCEN = ELON0
    NFPHTYP = 0
    DO JGL = 1,NLAT(1)
      NFPRGRI(JGL) = NLON(1)
    ENDDO
    FPNLGINC = 1._JPRB

    IF (LFPBOYD) THEN
      NFPMAX(1) = (NFPBUY-NFPBLY+1)/2 ! linear truncation as default
      NMFPMAX   = (NFPBUX-NFPBLX+1)/2 ! linear truncation as default
    ELSE
      Z1=(REAL(NLAT(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      Z2=(REAL(NLON(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      NFPMAX(1) = INT(Z1)
      NMFPMAX   = INT(Z2)
    ENDIF


    FPLON0=ELON0*ZRDTODG
    FPLAT0=ELAT0*ZRDTODG
    LFPMRT=LMRT
    FPLX=ELX
    FPLY=ELY

  ENDIF
ENDIF
NFPDISTRIB=0

!*       2. READ NAMELIST
!           -------------

!     Read everything
CALL POSNAM(NULNAM,'NAMFPG')
READ(NULNAM,NAMFPG)

IF (NFPLEV /= NFLEVG) THEN
!       Set a default value for FPVALH,FPVBH if possible
  CALL SUDEFO_VV1(LECMWF,NFPLEV,FPVALH,FPVBH,YRVAB%VP00)
!       Posible modification of FPVALH,FPVBH from namelist
  CALL POSNAM(NULNAM,'NAMFPG')
  READ(NULNAM,NAMFPG)
ENDIF

!*       3. CHECK VALUES
!           ------------

IF (NFPCT0 < 0) THEN     ! horizontal interpolations only
  NFPLEV = NFLEVG
  DO JLEV = 0,NFLEVG
    FPVALH(JLEV) = YRVAB%VAH(JLEV)
    FPVBH (JLEV) = YRVAB%VBH(JLEV)
  ENDDO
ENDIF

LFPOSVER=(NFPLEV == NFLEVG) &
 & .AND.(MAXVAL(ABS(FPVALH(0:NFLEVG)-YRVAB%VAH(0:NFLEVG)))<ZEPS) &
 & .AND.(MAXVAL(ABS(FPVBH(0:NFLEVG)-YRVAB%VBH(0:NFLEVG)))<ZEPS)

IF (CFPFMT == 'MODEL'.AND..NOT.LELAM) THEN

  FPSTRET = RSTRET
  NFPTTYP = NSTTYP
  FPMUCEN = RMUCEN
  FPLOCEN = RLOCEN
  NFPHTYP = NHTYP
  DO JGL = 1,NDGLG
    NFPRGRI(JGL) = NLOENG(JGL)
  ENDDO
  IF (.NOT.LFPART2) FPNLGINC = 999._JPRB
  NFPMAX(1) = NSMAX
  NMFPMAX   = 1

  FPLON0 = 0._JPRB
  FPLAT0 = 0._JPRB
  LFPMRT = .FALSE.
  FPLX = 0._JPRB
  FPLY = 0._JPRB
  LFPMAP = .TRUE.
  FPRPK = -9._JPRB

ELSEIF (CFPFMT == 'LALON') THEN

  FPSTRET = 1._JPRB
  NFPHTYP = 0
  FPNLGINC = 1._JPRB

  IF (.NOT.LELAM) THEN
    DO J = 1, NFPDOM
      Z1=(360._JPRB*REAL(NLON(J),JPRB)/MAX(RLONE(J)-RLONW(J),ZEPS)-1.0_JPRB)/ &
       & 3._JPRB  
      Z2=(360._JPRB*REAL(NLAT(J),JPRB)/MAX(RLATN(J)-RLATS(J),ZEPS)-1.0_JPRB)/ &
       & 3._JPRB  
      ZNFMAX=MIN(Z1,Z2)
      NFPMAX(J) = INT(ZNFMAX)
    ENDDO
  ELSE
    DO J = 1, NFPDOM
      Z1=(REAL(NLAT(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      Z2=(REAL(NLON(1),JPRB)-1.0_JPRB)/3._JPRB+ZEPS
      ZNFPMAX=MIN(Z1,Z2)
      NFPMAX(J) = INT(ZNFPMAX)
    ENDDO
  ENDIF
  NMFPMAX = 1

  FPLON0 = 0._JPRB
  FPLAT0 = 0._JPRB
  LFPMRT = .FALSE.
  FPRPK = -9._JPRB
  FPLX = 0._JPRB
  FPLY = 0._JPRB
  LFPMAP = .TRUE.

ELSEIF (CFPFMT == 'MODEL'.AND.LELAM) THEN

  FPSTRET = 1._JPRB
  NFPTTYP = 1
  FPMUCEN = 1._JPRB
  FPLOCEN = 0._JPRB
  NFPHTYP = 0
  DO JGL = 1,NLAT(1)
    NFPRGRI(JGL) = NLON(1)
  ENDDO
  IF (.NOT.LFPART2) FPNLGINC = 999._JPRB

  NFPMAX(1) = NSMAX
  NMFPMAX   = NMSMAX

  FPLON0=ELON0*ZRDTODG
  FPLAT0=ELAT0*ZRDTODG
  LFPMRT = LMRT
  FPLX=ELX
  FPLY=ELY
  LFPMAP=LMAP
  FPRPK=ERPK

ELSEIF (CFPFMT == 'GAUSS') THEN

  IF (NFPHTYP == 0) THEN
    DO JGL = 1,NLAT(1)
      NFPRGRI(JGL) = NLON(1)
    ENDDO
  ELSE
!   Ensure symetry of the grid
    DO JGL = 1, NLAT(1)/2
      NFPRGRI(NLAT(1)+1-JGL) = NFPRGRI(JGL)
    ENDDO
  ENDIF

  NMFPMAX = 1

  FPLON0 = 0._JPRB
  FPLAT0 = 0._JPRB
  LFPMRT = .FALSE.
  FPRPK = -9._JPRB
  FPLX = 0._JPRB
  FPLY = 0._JPRB
  LFPMAP = .TRUE.

ELSEIF (CFPFMT == 'LELAM') THEN

  LFPMAP  = FPSTRET >= 0.0_JPRB
  FPSTRET = 1._JPRB
  NFPHTYP = 0
  DO JGL = 1,NLAT(1)
    NFPRGRI(JGL) = NLON(1)
  ENDDO

ENDIF

IF (NFPTTYP == 1) THEN
  FPMUCEN = 1._JPRB
  FPLOCEN = 0._JPRB
ENDIF

IF (.NOT.LFPMAP) THEN
  FPRPK = -9._JPRB
ENDIF

IERR = 0

IF (NFPTTYP /=2 .AND. NFPTTYP /=1) THEN
  IERR = IERR+1
  WRITE(NULERR,*) 'ERROR NFPTTYP'
ENDIF

IF (CFPFMT == 'GAUSS'.OR.(CFPFMT == 'MODEL'.AND..NOT.LELAM)) THEN

  IF ((FPSTRET-1.0_JPRB) < -ZEPS) THEN
    IERR = IERR+1
    WRITE(NULERR,*)  'FPSTRET<1. FORBIDDEN, CHANGE THE POLE !'
  ENDIF
  IF (NFPHTYP /= 2.AND.NFPHTYP /= 0) THEN
    IERR = IERR+1
    WRITE(NULERR,*) 'ERROR NFPHTYP'
  ELSEIF (NFPHTYP /= 0) THEN
    DO JGL = 1, (NLAT(1)+1)/2
      IF (NFPRGRI(JGL) < 1.OR. NFPRGRI(JGL) > NLON(1)) THEN
        IERR = IERR+1
        WRITE (UNIT=CL,FMT='(''ERROR NFPRGRI('',I3,'')'')') JGL
        WRITE(NULERR,*) CL
        CL = ' '
      ENDIF
    ENDDO
  ENDIF

ELSEIF (CFPFMT == 'LELAM'.OR.(CFPFMT == 'MODEL'.AND.LELAM)) THEN
  IF (LFPMRT .AND. (ABS(FPLAT0) >= ZEPS)) THEN
    WRITE(NULOUT,*) 'SUFPG: FPLAT0=',FPLAT0,&
    & ' MUST BE EQUAL ZERO IF LFPMRT IS TRUE!'
    CALL ABOR1('SUFPG: LFPMRT & FPLAT0 INCONSISTENT')
  ENDIF
ENDIF

IF (NFPLEV > JPMXLE) THEN
  IERR = IERR+1
  WRITE(NULERR,*)  ' NFPLEV BIGGER THAN PARAMETER JPMXLE'
ENDIF

IF ((ABS(FPVALH(NFPLEV)) > ZEPS).OR.&
   & (ABS(FPVBH(0)) > ZEPS).OR.&
   & (ABS(FPVBH(NFPLEV)-1.0_JPRB) > ZEPS)) THEN  
  IERR=IERR+1
  WRITE(NULERR,*)  ' WRONG LIMITS *FPVALH* OR *FPVBH*'
ENDIF
IF (NFP3S > NFPLEV) THEN
  IERR = IERR+1
  WRITE (UNIT=CL,FMT='(''NFP3S CANNOT BE GREATER THAN NFPLEV'')')
  WRITE(NULERR,*) CL
  CL = ' '
ENDIF
DO JLEV = 1, NFP3S
  IF (NRFP3S(JLEV) < 1.OR. NRFP3S(JLEV) > NFPLEV) THEN
    IERR = IERR+1
    WRITE (UNIT=CL,FMT='(''ERROR NRFP3S('',I3,'')'')') JLEV
    WRITE(NULERR,*) CL
  ENDIF
ENDDO

DO J = 1, NFPDOM
  IF (NFPMAX(J) <= 0) THEN
    IERR = IERR+1
    WRITE (UNIT=CL,FMT='(''ERROR NFPMAX('',I2,'')'')') J
    WRITE(NULERR,*) CL
    CL = ' '
  ENDIF
ENDDO
IF (NMFPMAX < 0) THEN
  IERR = IERR+1
  WRITE (UNIT=CL,FMT='(''ERROR NMFPMAX'')')
  WRITE(NULERR,*) CL
  CL = ' '
ENDIF

IF (IERR > 0) CALL ABOR1('SUFPG: ABOR1 CALLED')

LFPNEWGRID=.FALSE.
IF ((CFPFMT == 'GAUSS'.OR.CFPFMT == 'MODEL').AND..NOT.LELAM) THEN
  IF (ABS(FPSTRET-RSTRET) > ZEPS) LFPNEWGRID=.TRUE.
  IF (NFPTTYP /= NSTTYP)           LFPNEWGRID=.TRUE.
  IF (ABS(FPMUCEN-RMUCEN) > ZEPS) LFPNEWGRID=.TRUE.
  IF (ABS(FPLOCEN-RLOCEN) > ZEPS) LFPNEWGRID=.TRUE.
  IF (NLON(1) /= NDLON)            LFPNEWGRID=.TRUE.
  IF (NLAT(1) /= NDGLG) THEN
    LFPNEWGRID=.TRUE.
  ELSE
    DO JGL=1,NDGLG
      IF (NFPRGRI(JGL) /= NLOENG(JGL)) THEN
        LFPNEWGRID=.TRUE.
        EXIT
      ENDIF
    ENDDO
  ENDIF
ELSEIF((CFPFMT == 'LELAM'.OR.CFPFMT == 'MODEL').AND.LELAM) THEN
  IF (LMAP) THEN
    Z=ABS(MOD(FPLON0  -ELON0*ZRDTODG,360._JPRB))
    IF (Z > ZEPS.AND.(360._JPRB-Z) > ZEPS) LFPNEWGRID=.TRUE.
    Z=ABS(MOD(FPLAT0  -ELAT0*ZRDTODG,360._JPRB))
    IF (Z > ZEPS.AND.(360._JPRB-Z) > ZEPS) LFPNEWGRID=.TRUE.
    Z=ABS(MOD(RLATC(1)-ELATC*ZRDTODG,360._JPRB))
    IF (Z > ZEPS.AND.(360._JPRB-Z) > ZEPS) LFPNEWGRID=.TRUE.
    Z=ABS(MOD(RLONC(1)-ELONC*ZRDTODG,360._JPRB))
    IF (Z > ZEPS.AND.(360._JPRB-Z) > ZEPS) LFPNEWGRID=.TRUE.
    IF ((LMRT.AND..NOT.LFPMRT).OR.(.NOT.LMRT.AND.LFPMRT)) LFPNEWGRID=.TRUE.
    IF (ABS(RDELX(1)-EDELX) > ZEPS) LFPNEWGRID=.TRUE.
    IF (ABS(RDELY(1)-EDELY) > ZEPS) LFPNEWGRID=.TRUE.
  ELSE
    IF (ABS(FPLX-ELX) > ZEPS)        LFPNEWGRID=.TRUE.
    IF (ABS(FPLY-ELY) > ZEPS)        LFPNEWGRID=.TRUE.
  ENDIF
  IF (NFPLUX /= NDLUXG)               LFPNEWGRID=.TRUE.
  IF (NFPGUX /= NDGUXG)               LFPNEWGRID=.TRUE.
  IF (NFPTTYP /=1)                    LFPNEWGRID=.TRUE.
ELSE
  LFPNEWGRID=.TRUE.
ENDIF

LLESAME=LELAM.AND.(.NOT.LFPNEWGRID).AND.(NLON(1) == NDLON).AND.(NLAT(1) == NDGLG)

! Actual number of points in the extension zone
IF (LFPBOYD) THEN
  ILON=NFPBUX-NFPBLX+NFPBWX+1
  ILAT=NFPBUY-NFPBLY+NFPBWY+1
  IEGP=ILON*ILAT-(ILON-NFPBEX)*(ILAT-NFPBEY)
ELSE
  IEGP=NLAT(1)*NLON(1)-NFPLUX*NFPGUX
ENDIF
LFPEZO=(CFPFMT == 'LELAM').AND.(IEGP > 0).AND..NOT.LLESAME

IF (CFPFMT=='MODEL') THEN
  LFPNEWSPEC=.FALSE.
ELSE
! Test on latitudes, longitudes to check the linearity of the grid.
  IF (LFPBOYD) THEN
    LFPNEWSPEC=(NFPMAX(1) /= NSMAX .OR. (NFPBUX-NFPBLX+NFPBWX+1) /= NDLON)
    IF (LELAM) THEN
      LFPNEWSPEC=LFPNEWSPEC .OR. (NMFPMAX /= NMSMAX .OR. (NFPBUY-NFPBLY+NFPBWY+1) /= NDGLG)
    ENDIF
  ELSE
    LFPNEWSPEC=(NFPMAX(1) /= NSMAX .OR. NLON(1) /= NDLON)
    IF (LELAM) THEN
      LFPNEWSPEC=LFPNEWSPEC .OR. (NMFPMAX /= NMSMAX .OR. NLAT(1) /= NDGLG)
    ENDIF
  ENDIF
ENDIF

LHPOS=LFPNEWGRID.OR.LFPEZO
! Unfortunately, for now climatology is supported only through the horizontal
! interpolations mechanizm, so we should extend the activation of lhpos :
LHPOS=LHPOS.OR.(NFPCLI>0)
! Should only the truncation change, the lhpos could remain .false. But this
! mean going to apache via pos, which is what we currently do in nfpos=927 under
! the condition lfpart2. For now, lfpart2 is not yet replaced by a more flexible
! code in pos/vpos, therefore we force lhpos=true (though the mechanism already
! works for surface-independent post-processing) :
LHPOS=LHPOS.OR.(NFPOS==2 .AND. LFPNEWSPEC)
! Alas again, if nfpos=1 there is no mechanism yet to transfer the output arrays from
! pos.f90 (gpp, hfpbuf) directly to the input arrays for fullpos I/Os (hfpbuf)
! so we should extend again the activation of lhpos :
LHPOS=LHPOS.OR.(NFPOS==1)
! (However it would work exceptionally if no spectral fit).


!*       5. GLOBAL NUMBER OF OUTPUT POINTS
!           ------------------------------

NFPRGPG = 0
NFPSIZEG(:)=0
DO J=1, NFPDOM
  IF (CFPFMT == 'GAUSS'.OR.(CFPFMT == 'MODEL'.AND..NOT.LELAM)) THEN
!   Gaussian grid
    DO JGL = 1, NLAT(J)
      NFPSIZEG(J) = NFPSIZEG(J) + NFPRGRI(JGL)
    ENDDO
  ELSE
    NFPSIZEG(J)=NLAT(J)*NLON(J)
  ENDIF
  NFPRGPG=NFPRGPG+NFPSIZEG(J)
ENDDO
IF (NFPRGPG <= 0) THEN
  CALL ABOR1('SUFPG : NO GRIDPOINT FOR POST-PROCESSING (NFPRGPG<=0) !?')
ENDIF


!*       5. DECIDE ON THE SHAPE OF POST-PROCESSING BUFFERS

! Use model-shaped buffer if input grid and output grid are exactly identical:
IF (.NOT.LELAM) THEN
  LFPOSBUF=LFPNEWGRID
ELSE
  LFPOSBUF=.NOT.LLESAME
ENDIF

LLFPTRANS=(LFPNEWGRID.OR.LFPNEWSPEC.OR.LFPEZO) .AND. &
        & (NFITP==2 .OR. NFITT==2 .OR. NFITV==2 .OR. NFITI==2 .OR. NFITH==2 .OR. NFITS==2)
! In the case of the configuration e928 the spectral transforms are forced
! in order to smooth the map factor in spectral space and validate nfpos=2
! The conf 927 is left bugged for safe validation ;-)
! However this can work only with the new E-zone management and nproc=1
! unless the distribution nfpdistrib=1 can match the spectral distribution
IF ((CFPFMT == 'LELAM').AND.(NFPOS==928)) THEN
  IF (LFPBOYD) THEN
    IF (NPROC==1 .OR.(MOD((NFPBUY-NFPBLY+NFPBWY+1),NPROC)==0 .AND. NPRGPEW==1)) THEN
      LLFPTRANS=.TRUE.
    ELSE
      WRITE(NULOUT,*) 'POSSIBLE PROBLEMS :'
      WRITE(NULOUT,*) ' NPRGPEW > 1'
      WRITE(NULOUT,*) ' MOD((NFPBUY-NFPBLY+NFPBWY+1),NPROC) /= 0'
      CALL ABOR1('SUFPG:(E)E928 usage is restricted to match (E)E002')
    ENDIF
  ELSE
    IF (NPROC==1 .OR.(MOD(NLAT(1),NPROC)==0 .AND. NPRGPEW==1)) THEN
      LLFPTRANS=.TRUE.
    ELSE
      WRITE(NULOUT,*) 'POSSIBLE PROBLEMS :'
      WRITE(NULOUT,*) ' NPRGPEW > 1'
      WRITE(NULOUT,*) ' MOD(NLAT(1),NPROC) /= 0'
      CALL ABOR1('SUFPG:(E)E928 usage is restricted to match (E)E002')
    ENDIF
  ENDIF
ENDIF

! Overwrite the value of NFPDISTRIB if necessary :
IF (LFPOSBUF) THEN
  IF (NPROC > 1) THEN
    IF (LLFPTRANS) THEN
!     The enhanced distribution is mandatory
      NFPDISTRIB=2
!     Temporary
      IF ((CFPFMT == 'LELAM').AND.(NFPOS==928)) THEN
        IF (LFPBOYD) THEN
          IF (NPROC==1 .OR.(MOD((NFPBUY-NFPBLY+NFPBWY+1),NPROC)==0 .AND. NPRGPEW==1)) THEN
            NFPDISTRIB=1
          ENDIF
        ELSE
          IF (NPROC==1 .OR.(MOD(NLAT(1),NPROC)==0 .AND. NPRGPEW==1)) THEN
            NFPDISTRIB=1
          ENDIF
        ENDIF
      ENDIF
    ELSEIF (NFPSURFEX == 1) THEN
!     Distribution is mandatory but we can (still) use the basic one
      NFPDISTRIB=MIN(MAX(NFPDISTRIB,1),2)
    ELSE
!     Distribution is optional
      NFPDISTRIB=MIN(MAX(NFPDISTRIB,0),2)
    ENDIF
  ELSE
!   Distribution is meaningless
    NFPDISTRIB=0
  ENDIF
ELSE
! No fullpos buffer => Distribution is meaningless
  NFPDISTRIB=0
ENDIF

! Compute NFPTRANS & NFPGRID :
IF (LLFPTRANS) THEN
! Needs to setup a spectral transform for each subdomain
  NFPTRANS=NFPDOM
  NFPGRID=0
ELSEIF (NFPDISTRIB==2) THEN
! Needs to setup a gridpoint distribution for each subdomain
  NFPTRANS=0
  NFPGRID=NFPDOM
ELSEIF (CFPFMT=='GAUSS' .AND. (LFPNEWGRID .OR. LFPNEWSPEC)) THEN
! Needs to setup a gridpoint distribution to get the gaussian latitudes & linear grid anyway
  NFPTRANS=0
  NFPGRID=NFPDOM
ELSE
  NFPTRANS=0
  NFPGRID=0
ENDIF

! Total number of calls to the spectral transforms package :
KNUMRESOL=MAX(NFPTRANS,NFPGRID)

!*       6. PRINT OUT FINAL VALUES
!           ----------------------

IF (LOUTPUT.AND.NPRINTLEV >= 1) THEN
  WRITE(UNIT=NULOUT,FMT='('' COMMON YOMFPG'')')
  WRITE(UNIT=NULOUT,FMT='('' NFPTTYP = '',&
   & I6,'' NFPHTYP = '',I6)') NFPTTYP, NFPHTYP  
  WRITE(UNIT=NULOUT,FMT='('' FPMUCEN = '',E15.7,'' FPLOCEN = '',&
   & E15.7,'' FPSTRET = '',E15.7,'' FPNLGINC = '',E15.7)') &
   & FPMUCEN,FPLOCEN,FPSTRET,FPNLGINC  
  IF (CFPFMT == 'GAUSS'.OR.(CFPFMT == 'MODEL'.AND..NOT.LELAM)) THEN
    WRITE(UNIT=NULOUT,FMT='('' (J,NFPRGRI) '')')
    WRITE(UNIT=NULOUT,FMT='(8(1X,''('',I4,I4,I4,'')''))')&
     & (J,NFPRGRI(J),J = 1,NLAT(1))  
  ENDIF
  WRITE(UNIT=NULOUT,FMT='('' LFPMAP = '',L2)') LFPMAP
  IF (.NOT.LFPMAP) THEN
    WRITE(UNIT=NULOUT,FMT='('' FPLX = '',E15.7,'' FPLY = '',E15.7)') FPLX, FPLY
  ENDIF
  WRITE(UNIT=NULOUT,FMT='('' FPLON0 = '',E15.7,'' FPLAT0 = '',E15.7, &
   & '' FPRPK = '',E15.7)') FPLON0,FPLAT0,FPRPK
  WRITE(UNIT=NULOUT,FMT='('' LFPMRT = '',L2)') LFPMRT
  WRITE(UNIT=NULOUT,FMT='('' (J  NFPMAX  NFPSIZEG) '')')
  WRITE(UNIT=NULOUT,FMT='(10('' ('',I2,2X,I5,2X,I5,'')''))')&
   & (J,NFPMAX(J),NFPSIZEG(J), J = 1,NFPDOM)  
  WRITE(UNIT=NULOUT,FMT='('' NMFPMAX = '',I6)')NMFPMAX

  WRITE(UNIT=NULOUT,FMT='('' NFPLEV  = '',I6)') NFPLEV
  DO JLEV = 0,NFPLEV
    WRITE(UNIT=NULOUT,FMT = '('' FPVALH('',I2,'') = '',&
     & F12.6,''     FPVBH('',I2,'') = '',F12.10)')&
     & JLEV,FPVALH(JLEV),JLEV,FPVBH(JLEV)  
  ENDDO
ENDIF
IF(LTRACEFP) THEN
  WRITE(UNIT=NULOUT,FMT='('' LFPEZO = '',L2,'' LFPNEWGRID = '',L2, &
   & '' LFPNEWSPEC = '',L2'' LLESAME = '',L2, '' LFPOSBUF = '',L2, &
   & '' LHPOS = '',L2)')  &
   & LFPEZO,LFPNEWGRID, LFPNEWSPEC, LLESAME, LFPOSBUF, LHPOS
  WRITE(UNIT=NULOUT,FMT='('' NFPRGPG = '',I6)') NFPRGPG
  WRITE(UNIT=NULOUT,FMT='('' NFPDISTRIB = '',I2, '' NFPTRANS = '',I2, &
   &  '' NFPGRID = '',I2)') NFPDISTRIB, NFPTRANS, NFPGRID
ENDIF
CALL INI_IOSTREAM(KFPMAX=NFPMAX)

!-----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPG',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPG
