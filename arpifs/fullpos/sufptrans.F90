SUBROUTINE SUFPTRANS(KMDLRESOL)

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

!     Modifications.
!     --------------
!        ORIGINAL : 24-Aug-2010
!------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB     ,JPIM
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULNAM
USE YOMCST   , ONLY : RPI
USE YOMCT0   , ONLY : LELAM
USE PARFPOS  , ONLY : JPOSDOM
USE YOMFPC   , ONLY : CFPFMT   ,NFPDOM
USE YOMFPD   , ONLY : NLAT     ,NFPNOEXTZG,NFPNOEXTZL
USE YOMFPG   , ONLY : NFPMAX   ,NMFPMAX  ,NFPRGRI  ,FPLX     ,FPLY      &
 & ,NFPTRANS ,NFPGRID ,FPNLGINC,NFPDISTRIB,LFPNEWSPEC,LFPNEWGRID
USE YOMFPTRANS,ONLY : NMDLRESOL,NFPRESOL ,LETRANS

!------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), OPTIONAL, INTENT(IN) :: KMDLRESOL

!------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JDOM,IRESOL,INOEXTZG(NFPDOM), INOEXTZL(NFPDOM),IMAX_RESOL
LOGICAL            :: LLINEAR_GRID(NFPDOM) ! Linear vs quadratic grid
LOGICAL            :: LLSPLIT(JPOSDOM) ! Split latitudes or not
LOGICAL            :: LLGRIDONLY(NFPDOM) ! Grid only or grid + spectral
REAL(KIND=JPRB)    :: ZEPS,Z2PI,ZEXWN(NFPDOM),ZEYWN(NFPDOM)

REAL(KIND=JPRB)    :: ZHOOK_HANDLE

!------------------------------------------------------------------

NAMELIST /NAMFPTRANS/ LLSPLIT

INTERFACE
#include "setup_trans.h"
#include "esetup_trans.h"
END INTERFACE

#include "posnam.intfb.h"

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPTRANS',0,ZHOOK_HANDLE)
!------------------------------------------------------------------

!*         1. INITIALIZATIONS
!             ---------------

ZEPS=0.01_JPRB
Z2PI=2.0_JPRB*RPI
INOEXTZL(1:NFPDOM)=NFPNOEXTZL
INOEXTZG(1:NFPDOM)=NFPNOEXTZG
IMAX_RESOL=SIZE(LETRANS)
ALLOCATE(NFPRESOL(NFPDOM))


!*         2. SETUP INPUT SPECTRAL TRANSFORMS PARAMETERS
!             ------------------------------------------

IF (PRESENT(KMDLRESOL)) THEN
  NMDLRESOL=KMDLRESOL
  IRESOL=NMDLRESOL
  IF (IRESOL > IMAX_RESOL) THEN
    WRITE(NULOUT,*) 'IRESOL = ',IRESOL,' SIZE(LETRANS) = ',IMAX_RESOL
    CALL ABOR1('SUFPTRANS : ARRAY LETRANS IS TOO SMALL - CASE MODEL')
  ENDIF
  LETRANS(IRESOL)=LELAM
  WRITE(NULOUT,'('' NMDLRESOL = '',I3,'' LETRANS = '',L2)') NMDLRESOL,LETRANS(NMDLRESOL)
ENDIF

!*         3. SETUP OUTPUT GRIDS OR SPECTRAL TRANSFORMS
!             -----------------------------------------

!*           3.0 Identity cases
!                --------------

IF (CFPFMT=='MODEL' .AND..NOT.(PRESENT(KMDLRESOL))) THEN

  CALL ABOR1('SUFPTRANS : CFPFMT=MODEL NOT COMPATIBLE WITH A GRIDPOINT MODEL')

ELSEIF (PRESENT(KMDLRESOL) .AND. ( &
 &      CFPFMT=='MODEL' &
 & .OR. (.NOT.LFPNEWGRID .AND. .NOT.LFPNEWSPEC) &
 &    )) THEN

  DO JDOM=1,NFPDOM
    IRESOL=NMDLRESOL
    LETRANS(IRESOL)=LELAM
    NFPRESOL(JDOM)=IRESOL
    WRITE(NULOUT,'('' JDOM = '',I2,'' NFPRESOL = '',I3,'' LETRANS = '',L2)') &
    & JDOM,NFPRESOL(JDOM), LETRANS(NFPRESOL(JDOM))
  ENDDO

ELSEIF (MAX(NFPTRANS,NFPGRID) > 0) THEN

!*           3.1 Initializations
!                ---------------

  LLGRIDONLY(1:NFPDOM)=(NFPTRANS==0)

!*           3.2 Read namelist
!                -------------

! Notice : weighted distribution not yet supported.
  LLSPLIT(1:NFPDOM)=.TRUE.
  IF (NFPDISTRIB==2) THEN
    CALL POSNAM(NULNAM,'NAMFPTRANS')
    READ(NULNAM,NAMFPTRANS)
  ENDIF

!*           3.3 Setup transforms
!                ----------------

  DO JDOM=1,NFPDOM
    IF (CFPFMT == 'GAUSS') THEN
      LLINEAR_GRID(JDOM)=(FPNLGINC < ZEPS)
      CALL SETUP_TRANS(KSMAX=NFPMAX(JDOM),KDGL=NLAT(JDOM),KLOEN=NFPRGRI(1:NLAT(JDOM)), &
       & LDSPLIT=LLSPLIT(JDOM),LDGRIDONLY=LLGRIDONLY(JDOM),KRESOL=IRESOL)
      IF (IRESOL > IMAX_RESOL) THEN
        WRITE(NULOUT,*) 'IRESOL = ',IRESOL,' SIZE(LETRANS) = ',IMAX_RESOL
        CALL ABOR1('SUFPTRANS : ARRAY LETRANS IS TOO SMALL - CASE GAUSS')
      ENDIF
      LETRANS(IRESOL)=.FALSE.
    ELSEIF (CFPFMT == 'LELAM') THEN
      ZEXWN(JDOM)=Z2PI/FPLX
      ZEYWN(JDOM)=Z2PI/FPLY
      CALL ESETUP_TRANS(KSMAX=NFPMAX(JDOM),KDGL=NLAT(JDOM),KLOEN=NFPRGRI(1:NLAT(JDOM)), &
       & KMSMAX=NMFPMAX,KDGUX=NLAT(JDOM),PEXWN=ZEXWN(JDOM),PEYWN=ZEYWN(JDOM), &
       & KNOEXTZL=INOEXTZL(JDOM),KNOEXTZG=INOEXTZG(JDOM), &
       & LDSPLIT=LLSPLIT(JDOM),LDGRIDONLY=LLGRIDONLY(JDOM),KRESOL=IRESOL)
      IF (IRESOL > IMAX_RESOL) THEN
        WRITE(NULOUT,*) 'IRESOL = ',IRESOL,' SIZE(LETRANS) = ',IMAX_RESOL
        CALL ABOR1('SUFPTRANS : ARRAY LETRANS IS TOO SMALL - CASE LIMITED AREA')
      ENDIF
      LETRANS(IRESOL)=.TRUE.
    ELSE
      CALL ABOR1('SUFPTRANS : SPECTRAL TRANSFORMS FOR LALON DOMAINS NOT YET CODED')
    ENDIF
    NFPRESOL(JDOM)=IRESOL
    WRITE(NULOUT,'('' JDOM = '',I2,'' NFPRESOL = '',I3,'' LLSPLIT = '',L2, &
     & '' LETRANS = '',L2,'' LLGRIDONLY = '',L2)') JDOM,NFPRESOL(JDOM),LLSPLIT(JDOM), &
     & LETRANS(NFPRESOL(JDOM)),LLGRIDONLY(JDOM)
    IF (NFPRESOL(JDOM)==NMDLRESOL) THEN
      CALL ABOR1('SUFPTRANS INTERNAL ERROR : RESOLUTION INDICATOR ALREADY BUSY BY THE MODEL !')
    ENDIF
  ENDDO

ELSE

  ! We don't expect that such a resolution indicator exists
  NFPRESOL(:)=0

ENDIF

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUFPTRANS',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPTRANS
