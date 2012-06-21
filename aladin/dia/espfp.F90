SUBROUTINE ESPFP


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2   ,NFPAUXB  ,NPROMA   ,NGPBLKS
USE YOMAFN   , ONLY : TFP_DYNDS,TFP_U    ,TFP_V    ,TFP_VOR  ,TFP_DIV  ,&
           &TFP_ABS  ,TFP_STD  ,TFP_SHD  ,TFP_UJET ,TFP_VJET
USE YOMFP4L  , ONLY : NFLDAFPL ,NFLDDFPL ,NFLDFPXL ,NAUXFPL  ,&
            &NAUX3FPL ,NGT0FPL  ,NGT03FPL ,NSPAFPL  ,NSPDFPL
USE YOMFPSP  , ONLY : SPAFP    ,SPBFP
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMGEM   , ONLY : NGPTOT
USE YOMGC    , ONLY : GM

#ifdef DOC

!**** *ESPFP*  - PRE-TREATMENT FOR FULL-POS SPECTRAL OUTPUT IN CASE
!                OF PLANE GEOMETRY AND IN DISTRIBUTED MEMORY ENVIRONMENT

!     PURPOSE.
!     --------
!        To transform reduced wind-related fields into "real" values
!        Warning : the model is supposed to be limitted-area model
!        So no poles rows are expected.

!**   INTERFACE.
!     ----------
!       *CALL* *ESPFP*

!        EXPLICIT ARGUMENTS
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        this routine is inspired by ESPFPSM, MAXGPFV, SUGRXFUDM, SUSPECADM

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        C. FISCHER *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-01-14
!        Modified : June 1998 by P. Le Moigne: call to sc2rdg and sc2wrg
!                   00-11-02 R. Randriamampianina remove NIO... and LIO...
!                             phasing sc2rdg ->sc2rdgfp ; sc2wrg -> sc2wrgfp
!    R. El Khatib : 00-08-18 derived type
!    M. Szczech   : 01-03-15 phasing - moving ESPFPDM into ESPFP (lmessp cleaning)
!    R. El Khatib : 01-05-04 SPDFP replaced by SPBFP
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE



REAL_B :: ZREAL (NPROMA*NGPBLKS,NFPAUXB)
REAL_B :: ZPKBUF(NPROMA,NFPAUXB)
REAL_B :: ZSPEC(NSPEC2), ZREEL(NGPTOT)
REAL_B :: ZGM2(NGPTOT)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IFLD, IPCT, ISPA2L, IST, JFLD, JI, JJ, JJFLD, JKGLO, JSE

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLUPPER


INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE
!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

ZREAL=_ZERO_
ZPKBUF=_ZERO_
ZGM2=_ZERO_

ZGM2(1:NGPTOT) = GM(1:NGPTOT)*GM(1:NGPTOT)
WRITE(NULOUT,FMT='(''CONVERSION TO REAL WIND RELATED FIELDS ...'')')


!*       2. UNDERIVED FITTED POST-PROCESSED FIELDS
!           --------------------------------------

ISPA2L=NGT0FPL-NGT03FPL
DO JFLD=1,NSPAFPL
  IFLD=NFLDAFPL(JFLD)
  LLUPPER=(JFLD <= NSPAFPL-ISPA2L)
  IF (LLUPPER) THEN
    IF (IFLD == TFP_U%ICOD.OR.IFLD == TFP_V%ICOD) THEN
      WRITE(NULOUT,FMT='(A12)') TFP_DYNDS(IFLD)%CLNAME(1:12)
      DO JSE=1,NSPEC2
        ZSPEC(JSE)=SPAFP(JFLD,JSE)
      ENDDO
      CALL ESPEREE(1,1,ZSPEC,ZREEL)
      ZREEL(1:NGPTOT)=ZREEL(1:NGPTOT)*GM(1:NGPTOT)
      CALL EREESPE(1,1,ZSPEC,ZREEL)
      DO JSE=1,NSPEC2
        SPAFP(JFLD,JSE)=ZSPEC(JSE)
      ENDDO
    ENDIF
  ELSE
    IF (IFLD == TFP_UJET%ICOD.OR.IFLD == TFP_VJET%ICOD) THEN
      WRITE(NULOUT,FMT='(A16)') TFP_DYNDS(IFLD)%CLNAME
      DO JSE=1,NSPEC2
        ZSPEC(JSE)=SPAFP(JFLD,JSE)
      ENDDO
      CALL ESPEREE(1,1,ZSPEC,ZREEL)
      ZREEL(1:NGPTOT)=ZREEL(1:NGPTOT)*GM(1:NGPTOT)
      CALL EREESPE(1,1,ZSPEC,ZREEL)
      DO JSE=1,NSPEC2
        SPAFP(JFLD,JSE)=ZSPEC(JSE)
      ENDDO
    ENDIF
  ENDIF
ENDDO

!*       3. DERIVED FITTED POST-PROCESSED FIELDS
!           ------------------------------------

DO JFLD=1,NSPDFPL
  IFLD=NFLDDFPL(JFLD)
  IF (IFLD == TFP_VOR%ICOD.OR.&
   &IFLD == TFP_DIV%ICOD.OR.&
   &IFLD == TFP_STD%ICOD.OR.&
   &IFLD == TFP_SHD%ICOD.OR.&
   &IFLD == TFP_ABS%ICOD) THEN
    WRITE(NULOUT,FMT='(A12)') TFP_DYNDS(IFLD)%CLNAME(1:12)
    DO JSE=1,NSPEC2
      ZSPEC(JSE)=SPBFP(JFLD,JSE)
    ENDDO
    CALL ESPEREE(1,1,ZSPEC,ZREEL)
    ZREEL(1:NGPTOT)=ZREEL(1:NGPTOT)*ZGM2(1:NGPTOT)
    CALL EREESPE(1,1,ZSPEC,ZREEL)
    DO JSE=1,NSPEC2
      SPBFP(JFLD,JSE)=ZSPEC(JSE)
    ENDDO
  ENDIF
ENDDO


!*       5. SCAN UNFITTED FIELDS
!           --------------------


IF (NAUXFPL > 0) THEN
  DO JKGLO=1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IPCT=1
    CALL SC2RDG(GAUXBUF,IPCT,JKGLO,IST,IEND,ZPKBUF)
    DO JJ = IST,IEND
      DO JJFLD = 1,NFPAUXB
        ZREAL(JKGLO+JJ-1,JJFLD) =ZPKBUF(JJ,JJFLD)
      ENDDO
    ENDDO
  ENDDO
  DO JFLD=1,NAUXFPL
    IFLD=NFLDFPXL(JFLD)
    LLUPPER=(JFLD <= NAUX3FPL)
    IF (LLUPPER) THEN
      IF (IFLD == TFP_U%ICOD.OR.IFLD == TFP_V%ICOD) THEN
        WRITE(NULOUT,FMT='(A12)') TFP_DYNDS(IFLD)%CLNAME(1:12)
        DO JI=1,NGPTOT
          ZREAL(JI,JFLD)=ZREAL(JI,JFLD)*GM(JI)
        ENDDO
      ELSEIF (IFLD == TFP_VOR%ICOD.OR.&
       &IFLD == TFP_DIV%ICOD.OR.&
       &IFLD == TFP_STD%ICOD.OR.&
       &IFLD == TFP_SHD%ICOD.OR.&
       &IFLD == TFP_ABS%ICOD) THEN
        DO JI=1,NGPTOT
          ZREAL(JI,JFLD)=ZREAL(JI,JFLD)*ZGM2(JI)
        ENDDO
        WRITE(NULOUT,FMT='(A12)') TFP_DYNDS(IFLD)%CLNAME(1:12)
      ENDIF
    ELSE
      IF (IFLD == TFP_UJET%ICOD.OR.IFLD == TFP_VJET%ICOD) THEN
        DO JI=1,NGPTOT
          ZREAL(JI,JFLD)=ZREAL(JI,JFLD)*GM(JI)
        ENDDO
        WRITE(NULOUT,FMT='(A16)') TFP_DYNDS(IFLD)%CLNAME
      ENDIF
    ENDIF
  ENDDO
  DO JKGLO = 1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IPCT=1
    DO JJ = IST,IEND
      DO JJFLD = 1,NFPAUXB
        ZPKBUF(JJ,JJFLD) =ZREAL(JKGLO+JJ-1,JJFLD)
      ENDDO
    ENDDO
    CALL SC2WRG(GAUXBUF,IPCT,JKGLO,IST,IEND,ZPKBUF)
  ENDDO
ENDIF


WRITE(NULOUT,FMT='(''... DONE '')')

RETURN
END SUBROUTINE ESPFP
