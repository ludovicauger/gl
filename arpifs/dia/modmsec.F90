SUBROUTINE MODMSEC(KGRIBCD,KLEV,CDREPR,CDLTYPE,PSPEC)

!**** *MODMSEC*  - Modify GRIB headers

!     Purpose.  To modify the GRIB headers before calling GRIBEX.
!     --------

!**   Interface.
!     ----------
!        *CALL* *MODMSEC(...)

!        Explicit arguments :   KGRIBCD - GRIB code             (input)
!        --------------------   KLEV    - level                 (input)
!                               CDREPR  - representation type   (input)
!                               CDLTYPE - level type            (input)
!                               PSPEC   - data (spectral only)  (input)

!        Implicit arguments :  Common YOMGRB
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   FITSPEC - estimation of P for spectral data
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!       Original : 93-10-18
!       Modified : 95-01-25 M.Hamrud (packing factors for clouds etc.)
!       Modified : 95-10-03 N. Wedi ( new sections MSEC etc. )
!       Modified : 98-10-31 D.Dent  ( MSTEPLPP changed to NSTEPLPP)
! temporary version valid only for one subdomain 
!       Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of a commented part adding some polar values.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : CFCLASS  ,CTYPE    ,NCONF    ,LOBSC1   ,NSTEPINI
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY :  NSMAX, NSPEC2G
USE YOMDPHY  , ONLY : NCSS
USE YOMPHYDS , ONLY : NSOILBGB
USE YOMDYN   , ONLY : TSTEP
USE YOMFPC   , ONLY : CFPFMT
USE YOMGRB   , ONLY : MSEC1    ,MSEC4    ,NSTEPLPP ,MSEC2GG  ,&
 & NLOCGRB  ,NTOTENS  ,MSMAXNP  ,NBITSSH  ,NGRBZ    ,&
 & NGRBLNSP ,NGRBMX2T ,NGRBMN2T ,NGRBCLWC ,NGRBCIWC ,&
 & NGRBCC   ,NGRB10FG  
USE YOMVAR   , ONLY : NSIM4D, LTWGRA, LTWINC, LTWBGV, LTWCGL
USE YOMSKF   , ONLY : LTWSKFY, LTWSKFZ

USE YOMFPD   , ONLY : NLAT
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,NFPLEV

IMPLICIT NONE

INTERFACE
#include "surf_inq.h"
END INTERFACE

#include "abor1.intfb.h"
#include "fitspec.intfb.h"

!     EXTERNAL INTEGER FUNCTIONS
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBCD 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
CHARACTER         ,INTENT(IN)    :: CDREPR*2 
CHARACTER         ,INTENT(IN)    :: CDLTYPE*3 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPEC((NFPMAX(1)+1)*(NFPMAX(1)+2)) 
INTEGER(KIND=JPIM), EXTERNAL :: ISRCHEQ

INTEGER(KIND=JPIM) :: IDAY, IDAYLPP, IFPSPEC, IFPSPEC2, IHOUR,&
 & IHOURLPP, ILSI, ILSQ, ILST, IPTS, ISEC, ISECLPP, &
 & ISTEPLPP, ISTRUNC, JGL  

REAL(KIND=JPRB) :: ZBETA0, ZBETA1, ZBOT, ZP, ZTOP
REAL(KIND=JPRB) :: ZRDAT(NCSS),ZRDAW(NCSS)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*       1.    PREPARATIONS.
!              --------------

IF (LHOOK) CALL DR_HOOK('MODMSEC',0,ZHOOK_HANDLE)
CALL SURF_INQ(PRDAT=ZRDAT,PRDAW=ZRDAW)

IFPSPEC = (NFPMAX(1)+1)*(NFPMAX(1)+2)/2
IFPSPEC2 = IFPSPEC*2

!*       1.1   TIME INDICATORS
ISEC  = NSTEP*TSTEP

IF(CTYPE == 'fc'.AND.LOBSC1) THEN
  ISEC=ISEC+NSTEPINI*3600
ENDIF

IHOUR = ISEC/3600
IDAY  = IHOUR/24
IF (ISEC <= 0) THEN
  MSEC1(15) = 1
  MSEC1(16) = 0
  MSEC1(17) = 0
  IF(CTYPE == 'an') THEN
    MSEC1(18) = 0
  ELSE
    MSEC1(18) = 1
  ENDIF
ELSE
  IF(KGRIBCD == NGRBMX2T.OR.KGRIBCD == NGRBMN2T.OR.KGRIBCD == NGRB10FG) THEN
!       these parameters apply to time since the last post-processing step
    ISTEPLPP = NSTEPLPP(KGRIBCD)
    ISECLPP  = ISTEPLPP*TSTEP
    IHOURLPP = ISECLPP/3600
    IDAYLPP  = IHOURLPP/24
    IF (IHOUR <= 255) THEN
      MSEC1(15) = 1
      MSEC1(16) = IHOURLPP
      MSEC1(17) = IHOUR
      MSEC1(18) = 2
    ELSEIF (IHOUR <= 255*3) THEN
      MSEC1(15) = 10
      MSEC1(16) = IHOURLPP/3
      MSEC1(17) = IHOUR/3
      MSEC1(18) = 2
    ELSEIF (IHOUR <= 255*6) THEN
      MSEC1(15) = 11
      MSEC1(16) = IHOURLPP/6
      MSEC1(17) = IHOUR/6
      MSEC1(18) = 2
    ELSEIF (IHOUR <= 255*12) THEN
      MSEC1(15) = 12
      MSEC1(16) = IHOURLPP/12
      MSEC1(17) = IHOUR/12
      MSEC1(18) = 2
    ELSEIF (IHOUR <= 255*24) THEN
      MSEC1(15) = 2
      MSEC1(16) = IDAYLPP
      MSEC1(17) = IDAY
      MSEC1(18) = 2
    ELSE
      MSEC1(15) = 2
      MSEC1(16) = IDAY
      MSEC1(17) = 0
      MSEC1(18) = 10
    ENDIF
    NSTEPLPP(KGRIBCD) = NSTEP
  ELSE
    IF (IHOUR <= 255) THEN
      MSEC1(15) = 1
      MSEC1(16) = IHOUR
      MSEC1(18) = 0
    ELSEIF (IHOUR <= 65535) THEN
      MSEC1(15) = 1
      MSEC1(16) = IHOUR
      MSEC1(18) = 10
    ELSEIF (IHOUR <= 65535*3) THEN
      MSEC1(15) = 10
      MSEC1(16) = IHOUR/3
      MSEC1(18) = 10
    ELSEIF (IHOUR <= 65535*6) THEN
      MSEC1(15) = 11
      MSEC1(16) = IHOUR/6
      MSEC1(18) = 10
    ELSEIF (IHOUR <= 65535*12) THEN
      MSEC1(15) = 12
      MSEC1(16) = IHOUR/12
      MSEC1(18) = 10
    ELSE
      MSEC1(15) = 2
      MSEC1(16) = IDAY
      MSEC1(18) = 10
    ENDIF
    MSEC1(17) = 0
  ENDIF
ENDIF
MSEC1(19) = 0
MSEC1(20) = 0

!*        1.2   LEVEL(S)
IF(CDLTYPE(1:3) == 'SFC') THEN
  ILST = ISRCHEQ(NCSS,NSOILBGB(1,1),1,KGRIBCD)
  ILSQ = ISRCHEQ(NCSS,NSOILBGB(1,2),1,KGRIBCD)
  ILSI = ISRCHEQ(NCSS,NSOILBGB(1,3),1,KGRIBCD)
  IF(ILST <= NCSS) THEN
    MSEC1(7) = 112
    ZBOT     = SUM(ZRDAT(1:ILST))
    ZTOP     = ZBOT-ZRDAT(ILST)
    MSEC1(8) = MIN( ZTOP*100.0_JPRB+0.1_JPRB , 255._JPRB)
    MSEC1(9) = MIN( ZBOT*100.0_JPRB+0.1_JPRB , 255._JPRB)
  ELSEIF(ILSQ <= NCSS) THEN
    MSEC1(7) = 112
    ZBOT     = SUM(ZRDAW(1:ILSQ))
    ZTOP     = ZBOT-ZRDAW(ILSQ)
    MSEC1(8) = MIN( ZTOP*100.0_JPRB+0.1_JPRB , 255._JPRB)
    MSEC1(9) = MIN( ZBOT*100.0_JPRB+0.1_JPRB , 255._JPRB)
  ELSEIF(ILSI <= NCSS) THEN
    MSEC1(7) = 112
    ZBOT     = SUM(ZRDAW(1:ILSI))
    ZTOP     = ZBOT-ZRDAW(ILSI)
    MSEC1(8) = MIN( ZTOP*100.0_JPRB+0.1_JPRB , 255._JPRB)
    MSEC1(9) = MIN( ZBOT*100.0_JPRB+0.1_JPRB , 255._JPRB)
  ELSE
    MSEC1(7) = 1
    MSEC1(8) = 0
    MSEC1(9) = 0
  ENDIF
ELSEIF(CDLTYPE(1:2) == 'ML') THEN
  MSEC1(7) = 109
  MSEC1(8) = KLEV
  MSEC1(9) = KLEV
ELSEIF(CDLTYPE(1:2) == 'PL') THEN
  IF(KLEV >= 100) THEN
    MSEC1(7) = 100
    MSEC1(8) = KLEV/100
    MSEC1(9) = KLEV/100
  ELSE
    MSEC1(7) = 210
    MSEC1(8) = KLEV
    MSEC1(9) = KLEV
  ENDIF
ELSEIF(CDLTYPE(1:2) == 'PV') THEN
  MSEC1(7) = 117
  MSEC1(8) = KLEV
  MSEC1(9) = KLEV
ELSEIF(CDLTYPE(1:2) == 'TH') THEN
  MSEC1(7) = 113
  MSEC1(8) = KLEV
  MSEC1(9) = KLEV
ELSE
  WRITE(NULOUT,'('' MODMSEC - LEVEL TYPE NOT SUPPORTED '')')
  CALL ABOR1('MODMSEC: ABOR1 CALLED')
ENDIF

!*        1.3   PARAMETER
MSEC1(6) = KGRIBCD

!*        1.4   PACKING
IF(CDREPR == 'SH') THEN
  MSEC4(2) = NBITSSH
  MSEC4(4) = 64
  ISTRUNC  = MSMAXNP
  IF(KGRIBCD == NGRBZ   .AND.CDLTYPE(1:2) == 'ML') THEN
    MSEC4(17) = 500
  ELSEIF (KGRIBCD == NGRBLNSP.AND.CDLTYPE(1:2) == 'ML'&
     & .AND..NOT.(     LTWGRA .OR. LTWINC .OR. LTWBGV &
     & .OR. LTWCGL .OR. LTWSKFY .OR. LTWSKFZ)) THEN  
    MSEC4(17) = 500
  ELSEIF(ISTRUNC < NFPMAX(1) .AND. CFPFMT=="MODEL") THEN
    CALL FITSPEC(NSMAX,NSPEC2G,PSPEC,ISTRUNC,ZBETA0,ZBETA1)
    ZP        = -ZBETA1
    ZP        = MAX(-9.9_JPRB,MIN(9.9_JPRB,ZP))
    MSEC4(17) = INT(ZP*1000._JPRB)
  ELSE
    MSEC4(17) = 0
  ENDIF
  MSEC4(18) = ISTRUNC
  MSEC4(19) = ISTRUNC
  MSEC4(20) = ISTRUNC
ELSEIF(CDREPR == 'GG') THEN
  IF(KGRIBCD == NGRBCC) THEN
    MSEC4(2)  = 8
  ELSEIF(KGRIBCD == NGRBCLWC.AND.CDLTYPE(1:2) == 'PL') THEN
    MSEC4(2)  = 12
  ELSEIF(KGRIBCD == NGRBCIWC.AND.CDLTYPE(1:2) == 'PL') THEN
    MSEC4(2)  = 12
  ELSE
    MSEC4(2)  = 16
  ENDIF
  MSEC4(4)  = 0
  MSEC4(17) = 0
  MSEC4(18) = 0
  MSEC4(19) = 0
  MSEC4(20) = 0
ELSE
  WRITE(NULOUT,'('' MODMSEC - REPR .TYPE NOT SUPPORTED '')')
  CALL ABOR1('MODMSEC: ABOR1 CALLED')
ENDIF

!*        1.5   TYPE OF DATA/NUMBER OF DATA POINTS

IF(CDREPR == 'SH') THEN
  MSEC4(1) =  2*IFPSPEC
  MSEC4(3) = 128
ELSEIF(CDREPR == 'GG') THEN
  IPTS = 0
  DO JGL=1,NLAT(1)
    IPTS = IPTS+NFPRGRI(JGL)
  ENDDO

  MSEC4(1) = IPTS
  MSEC4(3) = 0
ELSE
  WRITE(NULOUT,'('' MODMSEC - REPR .TYPE NOT SUPPORTED '')')
  CALL ABOR1('MODMSEC: ABOR1 CALLED')
ENDIF

!*        1.6    VERTICAL CO-ORDINATE TABLE INCLUDED OR NOT
IF(CDREPR == 'GG') THEN
  IF(CDLTYPE(1:2) == 'ML') THEN
    MSEC2GG(12) = 2*(NFPLEV+1)
  ELSE
    MSEC2GG(12) = 0
  ENDIF
ENDIF

!*        1.7    ECMWF LOCAL GRIB
IF(NLOCGRB == 1.AND.NTOTENS == 0) THEN
  IF (ISEC <= 0) THEN
    IF(CTYPE == 'an') THEN
      MSEC1(39) = 2
    ELSEIF(CTYPE == 'oi') THEN
      MSEC1(39) = 4
    ELSEIF(CTYPE == '3v') THEN
      MSEC1(39) = 5
    ELSEIF(CTYPE == '4v') THEN
      MSEC1(39) = 6
    ELSEIF(CFCLASS == 'od'.OR.CTYPE == 'fg') THEN
      MSEC1(39) = 3
    ELSE
      MSEC1(39) = 9
    ENDIF
  ELSE
    IF(CTYPE == '4v') THEN
      MSEC1(39) = 6
    ELSE
      MSEC1(39) = 9
    ENDIF
  ENDIF
ENDIF

!     Set local sectors when SVs computation (CONF 601)
!     - MSEC1(37) = 9    (ECMWF local GRID use definition identifier)
!     - MSEC1(39) = 62   (Type: 62 for SVs)
!     - MSEC1(40) = 1035 (Stream: 1035 for ensemble)

IF(NLOCGRB == 9.AND.IABS(NCONF)/100 == 6) THEN
  MSEC1(37) = 9
  MSEC1(39) = 62
  MSEC1(40) = 1035
ENDIF

IF(NLOCGRB == 7.AND.IABS(NCONF)/100 == 8) THEN
  MSEC1(42) = NSIM4D
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MODMSEC',1,ZHOOK_HANDLE)
END SUBROUTINE MODMSEC

