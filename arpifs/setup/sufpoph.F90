SUBROUTINE SUFPOPH


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : CNMEXP   ,LARPEGEF ,LELAM
USE YOMFPC   , ONLY : CFPDIR   ,CFPFMT   ,CFPDOM   ,NFPDOM   ,&
            &NFPINCR ,LTRACEFP
USE YOMFPD   , ONLY : NLAT     ,NLON     ,RLATN    ,RLATS    ,RLONW    ,&
           &RLONE    ,NFPLUX   ,NFPGUX
USE YOMFPG   , ONLY : NFPMAX   ,NFPRGRI  ,FPVALH   ,FPVBH    ,&
            &RFPMU    ,RFPDX    ,RFPDY    ,NFPMEN   ,NFPLEV   ,&
            &NFPTTYP  ,NMFPMAX  ,NFPROTEQ ,&
            &FPMUCEN  ,FPLOCEN  ,FPSTRET  ,FPBETA   ,&
            &FPLX     ,FPLY     ,FPLONR   ,FPLATR   ,FPLON0   ,&
            &FPLAT0   ,FPRPK    ,LFPMAP
USE YOMFPOP  , ONLY : CFPFN    ,CFPCA    ,CFPFNBG  ,CFPCABG
USE YOMCST   , ONLY : RPI
USE YOMGEM   , ONLY : VP00

#ifdef DOC

!**** *SUFPOPH*  - INITIALIZE POST-PROCESSING FILE-HANDLING PARAMETERS

!     PURPOSE.
!     --------
!        INITIALIZE COMMON YOMFPOP WHICH CONTAINS POST-PROCESSING
!            FILE-HANDLING PARAMETERS

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPOPH*

!        EXPLICIT ARGUMENTS
!        --------------------
!        NONE.

!        IMPLICIT ARGUMENTS
!        --------------------
!        YOMFPOP
!        YOMFPC
!        PARFPOS, PARDIM

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        g radnoti: 95-02-28: aladin case
!        R. El Khatib : 97-07-17 : 
!         - case ALADIN files : no recomputation of corners by EGGX
!        Modified 98-08-10 by K. YESSAD: removal of LFPOLE option.
!         - removal of LFPOLE in YOMFPG.
!         - removal of LFPOLE in 'CALL SUFRAME'.
!        R. El Khatib : 99-03-10 : Variables for bogussing ; frame name more robust.
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


REAL_B :: ZVALH(0:NFPLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILENPR, ISTRON, ITRONC, J, JDOM, JLEV, IDOM

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLGARD

!     LOCAL REAL SCALARS
REAL_B :: ZBETA, ZLAT0, ZLATN, ZLATR, ZLATS, ZLON0,&
          &ZLONE, ZLONR, ZLONW, ZXWN, ZYWN


!*       1. SET FILE NAME FORMATS & FRAMES
!           ------------------------------

ILENPR=INDEX(CFPDIR,' ')-1
DO J=1, NFPDOM
  CFPFN(J)=CFPDIR(1:ILENPR)//CNMEXP(1:4)//CFPDOM(J)
  WRITE(UNIT=CFPCA(J),FMT='(''CADRE.SORTIE.#'',I2.2)') J
  IF (NFPINCR /= 0) THEN
    CFPFNBG(J)='BGPX'//CNMEXP(1:4)//CFPDOM(J)
    WRITE(UNIT=CFPCABG(J),FMT='(''CADRE.BOGUSS.#'',I2.2)') J
  ENDIF
ENDDO

IF (LARPEGEF) THEN

  DO JLEV=0,NFPLEV
    ZVALH(JLEV)=FPVALH(JLEV)/VP00
  ENDDO
  LLGARD = .TRUE.

!*       2. INITIALISE OUTPUT FRAME OF FILE *ARPEGE*
!           ----------------------------------------

  IF (CFPFMT == 'GAUSS'.OR.(CFPFMT == 'MODEL'.AND..NOT.LELAM)) THEN
    CALL SUFRAME(CFPCA(1),FPMUCEN,FPLOCEN,FPSTRET,NFPTTYP,&
     &NFPMAX(1),NLAT(1),NLON(1),NFPRGRI,NFPMEN,RFPMU,&
     &LLGARD,NFPLEV,VP00,ZVALH,FPVBH)

!*       3. INITIALISE OUTPUT FRAME OF FILE *ALADIN*
!           ----------------------------------------

  ELSEIF (CFPFMT == 'LELAM'.OR.(CFPFMT == 'MODEL'.AND.LELAM)) THEN
    ZLATN=RLATN(1)*RPI/180._JPRB
    ZLATS=RLATS(1)*RPI/180._JPRB
    ZLONE=RLONE(1)*RPI/180._JPRB
    ZLONW=RLONW(1)*RPI/180._JPRB
    ZLONR=FPLONR*RPI/180._JPRB
    ZLATR=FPLATR*RPI/180._JPRB
    ZLON0=FPLON0*RPI/180._JPRB
    ZLAT0=FPLAT0*RPI/180._JPRB
    ZBETA=FPBETA*RPI/180._JPRB
    ZXWN=_TWO_*RPI/FPLX
    ZYWN=_TWO_*RPI/FPLY
    ISTRON=MAX(0,MIN(11,NMFPMAX,NFPMAX(1))-1)
    IF (CFPFMT == 'MODEL') THEN
      IDOM = 1
    ELSEIF (CFPFMT == 'LELAM' .AND. &
     &.NOT.(NLON(1) == NFPLUX .AND. NLAT(1) == NFPGUX)) THEN
      IDOM = -1
    ELSE
      IDOM = 0
    ENDIF
    CALL SUEFRAME(CFPCA(1),ZBETA,LFPMAP,NMFPMAX,NFPMAX(1),NLAT(1),NLON(1),&
     &LLGARD,NFPROTEQ,ZLONR,ZLATR,ZLONW,ZLATS,ZLONE,ZLATN,ZLON0,ZLAT0,FPRPK,&
     &FPLX,FPLY,RFPDX(1),RFPDY(1),ZXWN,ZYWN,1,NFPLUX,1,NFPGUX,8,8,NFPLEV,VP00,&
     &ZVALH,FPVBH,IDOM,ISTRON)

!*       4. INITIALISE OUTPUT FRAMES OF FILE *LATLON*
!           -----------------------------------------

  ELSE
    DO J=1, NFPDOM
      ZLATN=RLATN(J)*RPI/180._JPRB
      ZLATS=RLATS(J)*RPI/180._JPRB
      ZLONE=RLONE(J)*RPI/180._JPRB
      ZLONW=RLONW(J)*RPI/180._JPRB
      ZLONR=FPLONR*RPI/180._JPRB
      ZLATR=FPLATR*RPI/180._JPRB
      ZLON0=FPLON0*RPI/180._JPRB
      ZLAT0=FPLAT0*RPI/180._JPRB
      ZBETA=FPBETA*RPI/180._JPRB
      ZXWN=0._JPRB
      ZYWN=0._JPRB
      ITRONC=11 ! arbitrary values since there are no spectral fields in
      ISTRON=10 ! such files
      IDOM = 0
      CALL SUEFRAME(CFPCA(J),ZBETA,LFPMAP,ITRONC,ITRONC,NLAT(J),NLON(J),&
       &LLGARD,NFPROTEQ,ZLONR,ZLATR,ZLONW,ZLATS,ZLONE,ZLATN,ZLON0,ZLAT0,FPRPK,&
       &FPLX,FPLY,RFPDX(J),RFPDY(J),ZXWN,ZYWN,1,NLON(J),1,NLAT(J),8,8,NFPLEV,&
       &VP00,ZVALH,FPVBH,IDOM,ISTRON)
    ENDDO
  ENDIF


!*      5. INITIALIZE PARAMETERS FOR GRIB CODING 
!          -------------------------------------

ELSE
  CALL SUFPGRIB
ENDIF


!*       6. PRINT OUT FILE NAMES AND FRAME NAMES
!           ------------------------------------

IF (NFPDOM >= 1) THEN
  IF(LTRACEFP) THEN
    WRITE(NULOUT,FMT='('' COMMON YOMFPOPH'')')
    DO JDOM=1, NFPDOM
      WRITE(NULOUT,FMT='('' FRAME = '',A16,'' FILE NAME = '',A180)')&
       &CFPCA(JDOM),CFPFN(JDOM)
      IF (NFPINCR /= 0) THEN
        WRITE(NULOUT,FMT='('' BACKGROUND FRAME = '',A16,&
         &'' BACKGROUND FILE NAME = '',A180)') CFPCABG(JDOM),&
         &CFPFNBG(JDOM)
      ENDIF
    ENDDO
  ENDIF
ENDIF

RETURN
END SUBROUTINE SUFPOPH
