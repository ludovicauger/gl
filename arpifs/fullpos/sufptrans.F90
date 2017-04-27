SUBROUTINE SUFPTRANS(YDFPUSERGEO,KMDLRESOL)

!**** *SUFPTRANS * - setup spectral transform for Fullpos

!     Purpose.  Initialize the transform package for each output resolution
!     --------

!**   Interface.  CALL SUFPTRANS
!     ----------

!     Explicit arguments :  None
!     --------------------
!        Called by SUBFPOS.

!     Externals.
!     ----------
!        (E)SETUP_TRANS  - resolution-dependent initialization

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Tayfun Dalkilic *TSMS* & R. El Khatib *Meteo-France*
!        ORIGINAL : 24-Aug-2010

!     Modifications.
!     --------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!        R. El Khatib 01-Sep-2015 Support for FFTW in LAM
!        R. El Khatib 15-Sep-2016 Flexible FFT package per domain (NFPFFTW)
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB     ,JPIM
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN   , ONLY : &
! Disabled for now & NULNAM,
 & NULOUT
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LELAM
USE YOMMP0   , ONLY : LSPLIT   ,NPROC
USE PARFPOS  , ONLY : JPOSDOM
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM
USE YOMFPD   , ONLY : NFPNOEXTZG, NFPNOEXTZL
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO
USE YOMFPG   , ONLY : NFPMAX, NMFPMAX, NFPTRANS, NFPGRID, FPNLGINC, NFPDISTRIB, LFPNEWSPEC, LFPNEWGRID, LFPEZO, NFPFFTW
USE YOMFPTRANS,ONLY : NMDLRESOL,NFPRESOL ,NFPSPEC2 ,NMDLSPEC2, NMDLPROC ,NFPSPOFF
USE YOMTRANS , ONLY : RDISTR_E

IMPLICIT NONE

TYPE (TFPUSERGEO),  INTENT(IN) :: YDFPUSERGEO(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KMDLRESOL

INTEGER(KIND=JPIM) :: JDOM,IRESOL,INOEXTZG(NFPDOM), INOEXTZL(NFPDOM)
INTEGER(KIND=JPIM) :: ISPEC2, IDGUX
LOGICAL            :: LLINEAR_GRID     ! Linear vs quadratic grid
LOGICAL            :: LLSPLIT(JPOSDOM) ! Split latitudes or not
LOGICAL            :: LLGRIDONLY(NFPDOM) ! Grid only or grid + spectral
LOGICAL            :: LLXRESOL        ! .TRUE. if fpos resol have been computed
LOGICAL            :: LLETRANS        ! Inquired LAM/Global flag
LOGICAL            :: LLFFTW, LLFFT992 ! control FFT package (FFTW vs FFT992)
REAL(KIND=JPRB)    :: ZEPS,Z2PI,ZEXWN(NFPDOM),ZEYWN(NFPDOM)

REAL(KIND=JPRB)    :: ZHOOK_HANDLE
!------------------------------------------------------------------

NAMELIST /NAMFPTRANS/ LLSPLIT

#include "setup_trans.h"
#include "esetup_trans.h"
#include "trans_inq.h"
#include "etrans_inq.h"

! Disabled for now #include "posnam.intfb.h"
#include "updtrans.intfb.h"

!------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPTRANS',0,ZHOOK_HANDLE)
ASSOCIATE(NLAT=>YDFPUSERGEO%NLAT, NFPGUX=>YDFPUSERGEO%NFPGUX, &
 & FPLX=>YDFPUSERGEO%FPLX, FPLY=>YDFPUSERGEO%FPLY)

!*         1. INITIALIZATIONS
!             ---------------

ZEPS=0.01_JPRB
Z2PI=2.0_JPRB*RPI
INOEXTZL(1:NFPDOM)=NFPNOEXTZL
INOEXTZG(1:NFPDOM)=NFPNOEXTZG
LLXRESOL=.FALSE.
ALLOCATE(NFPRESOL(NFPDOM))

! Provisional copy of the number of tasks from the model
NMDLPROC=NPROC


!*         2. SETUP INPUT SPECTRAL TRANSFORMS PARAMETERS
!             ------------------------------------------

NMDLRESOL=KMDLRESOL
IRESOL=NMDLRESOL
CALL UPDTRANS(IRESOL,LLETRANS)
WRITE(NULOUT,'('' NMDLRESOL = '',I3,'' LLETRANS = '',L2)') NMDLRESOL,LLETRANS
WRITE(NULOUT,'('' NMDLPROC = '',I3)') NMDLPROC


!*         3. SETUP OUTPUT GRIDS OR SPECTRAL TRANSFORMS
!             -----------------------------------------

!*           3.0 Identity cases
!                --------------

IF ((CFPFMT=='MODEL' .OR. (.NOT.(LFPNEWGRID .OR.LFPEZO) .AND. .NOT.LFPNEWSPEC) )) THEN

  DO JDOM=1,NFPDOM
    IRESOL=NMDLRESOL
    CALL UPDTRANS(IRESOL,LLETRANS)
    NFPRESOL(JDOM)=IRESOL
    LLGRIDONLY(JDOM)=.FALSE. ! we assume here that the model is spectral :-(
    WRITE(NULOUT,'('' JDOM = '',I2,'' NFPRESOL = '',I3,'' LLETRANS = '',L2)') &
    & JDOM,NFPRESOL(JDOM), LLETRANS
  ENDDO
  LLXRESOL=.TRUE.

ELSEIF (MAX(NFPTRANS,NFPGRID) > 0) THEN

!*           3.1 Initializations
!                ---------------

  LLGRIDONLY(1:NFPDOM)=(NFPTRANS==0)

!*           3.2 Read namelist
!                -------------

! Notice : weighted distribution not yet supported.
  LLSPLIT(1:NFPDOM)=.TRUE.
  IF (NFPDISTRIB==2) THEN
! Disabled for now CALL POSNAM(NULNAM,'NAMFPTRANS')
! Disabled for now READ(NULNAM,NAMFPTRANS)
  ENDIF
  IF (.NOT.(LFPNEWGRID.OR.LFPEZO)) LLSPLIT(1:NFPDOM)=LSPLIT

!*           3.3 Setup transforms
!                ----------------

  DO JDOM=1,NFPDOM
    LLFFT992=(NFPFFTW(JDOM)==0)
    LLFFTW=.NOT.LLFFT992
    LLINEAR_GRID=(FPNLGINC < ZEPS)
    IF (CFPFMT == 'GAUSS') THEN
      CALL SETUP_TRANS(KSMAX=NFPMAX(JDOM),KDGL=NLAT(JDOM),KLOEN=YDFPUSERGEO(JDOM)%NFPRGRI(1:NLAT(JDOM)), &
       & LDSPLIT=LLSPLIT(JDOM),LDGRIDONLY=LLGRIDONLY(JDOM), &
       & KRESOL=IRESOL,LDUSEFFTW=LLFFTW)
    ELSEIF (CFPFMT == 'LELAM') THEN
      ZEXWN(JDOM)=Z2PI/FPLX(JDOM)
      ZEYWN(JDOM)=Z2PI/FPLY(JDOM)
      IF (.NOT.(LFPNEWGRID.OR.LFPEZO)) THEN
!       Mimic the model distribution
        IDGUX=NFPGUX(JDOM)+INT((RDISTR_E*(NLAT(JDOM)-NFPGUX(JDOM))))
      ELSE
        IDGUX=NLAT(JDOM)
      ENDIF
      CALL ESETUP_TRANS(KSMAX=NFPMAX(JDOM),KDGL=NLAT(JDOM),KLOEN=YDFPUSERGEO(JDOM)%NFPRGRI(1:NLAT(JDOM)), &
       & KMSMAX=NMFPMAX,KDGUX=IDGUX,PEXWN=ZEXWN(JDOM),PEYWN=ZEYWN(JDOM), &
       & KNOEXTZL=INOEXTZL(JDOM),KNOEXTZG=INOEXTZG(JDOM), &
       & LDSPLIT=LLSPLIT(JDOM),LDGRIDONLY=LLGRIDONLY(JDOM),LDLINEAR_GRID=LLINEAR_GRID, &
       & KRESOL=IRESOL,LDUSEFFTW=LLFFTW)
    ELSE
      CALL ABOR1('SUFPTRANS : SPECTRAL TRANSFORMS FOR LALON DOMAINS NOT YET CODED')
    ENDIF
    NFPRESOL(JDOM)=IRESOL
    CALL UPDTRANS(IRESOL,LLETRANS)
    WRITE(NULOUT,'('' JDOM = '',I2,'' NFPRESOL = '',I3,'' LLSPLIT = '',L2, &
     & '' LLETRANS = '',L2,'' LLGRIDONLY = '',L2,'' LLFFT992 = '',L2, '' LLFFTW = '',L2 )')  &
     & JDOM,NFPRESOL(JDOM),LLSPLIT(JDOM),LLETRANS,LLGRIDONLY(JDOM),LLFFT992,LLFFTW
    IF (NFPRESOL(JDOM)==NMDLRESOL) THEN
      CALL ABOR1('SUFPTRANS INTERNAL ERROR : RESOLUTION INDICATOR ALREADY BUSY BY THE MODEL !')
    ENDIF
  ENDDO
  LLXRESOL=.TRUE.

ELSE

! We don't expect that such a resolution indicator exists
  NFPRESOL(:)=0
  LLXRESOL=.FALSE.

ENDIF

!*         4. SETUP OUTPUT SPECTRAL DIMENSION
!             -------------------------------

CALL UPDTRANS(NMDLRESOL,LLETRANS)
IF (LLETRANS) THEN
  CALL ETRANS_INQ(KRESOL=NMDLRESOL,KSPEC2=NMDLSPEC2)
ELSE
  CALL TRANS_INQ(KRESOL=NMDLRESOL,KSPEC2=NMDLSPEC2)
ENDIF
NFPSPEC2=0
ALLOCATE(NFPSPOFF(NFPDOM))
IF (LLXRESOL) THEN
  DO JDOM=1,NFPDOM
    NFPSPOFF(JDOM)=NFPSPEC2
    CALL UPDTRANS(NFPRESOL(JDOM),LLETRANS)
    IF (LLETRANS) THEN
      CALL ETRANS_INQ(KRESOL=NFPRESOL(JDOM),KSPEC2=ISPEC2)
    ELSE
      CALL TRANS_INQ(KRESOL=NFPRESOL(JDOM),KSPEC2=ISPEC2)
    ENDIF
    NFPSPEC2=NFPSPEC2+ISPEC2
  ENDDO
ENDIF


END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPTRANS',1,ZHOOK_HANDLE)

END SUBROUTINE SUFPTRANS
