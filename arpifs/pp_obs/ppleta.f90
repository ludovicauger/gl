SUBROUTINE PPLETA(KPROMA,KSTART,KPROF,KOPLEV,PXLEV,PSPT0,PPRES,&
                  &PLNPRES,KLOSP,PPH)


#include "tsmbkind.h"

USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV

#ifdef DOC

!**** *PPLETA*  - COMPUTE THE PRESSURES OF POST-PROCESSING ETA LEVELS

!     PURPOSE.
!     --------
!        COMPUTE THE PRESSURES OF POST-PROCESSING ETA LEVELS

!**   INTERFACE.
!     ----------
!       *CALL* *PPLETA*

!        EXPLICIT ARGUMENTS
!        --------------------
!             KPROMA      : horizontal dimension.                     (INPUT)
!             KSTART      : start of work.                            (INPUT)
!             KPROF       : depth of work.                            (INPUT)
!             KOPLEV      : number of output eta levels               (INPUT)
!             PXLEV       : output eta levels                         (INPUT)
!             PSPT0       : surface pressure                          (INPUT)
!             PPRES       : pressures of the ETA levels               (OUTPUT)
!             PLNPRES     : Ln-pressures of the ETA levels            (OUTPUT)
!             KLOSP       : =0 if PSPT0 is in Ln ; =1 otherwise       (INPUT)
!             PPH         : pressures of the ETA half levels          (OUTPUT)
!                           (.,.,0) : top half level
!                           (.,.,1) : bottom half level


!       IMPLICIT ARGUMENTS
!       ------------------
!             YOMFPG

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
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLOSP
INTEGER_M :: KOPLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART



REAL_B :: PSPT0(KPROMA), PPRES(KPROMA,KOPLEV), PLNPRES(KPROMA,KOPLEV)
REAL_B :: PXLEV(KOPLEV), PPH(KPROMA,KOPLEV,0:1)

!     ZPRESH, ZPRESF : HALF LEVEL, FULL LEVEL PRESSURES IN OUTPUT SYSTEM

REAL_B :: ZPRESH(KPROMA,0:NFPLEV),  ZPRESF (KPROMA,NFPLEV)
REAL_B :: ZVDELB(NFPLEV), ZVC(NFPLEV)
REAL_B :: ZDELP (KPROMA,NFPLEV), ZRDELP(KPROMA,NFPLEV)
REAL_B :: ZLNPR (KPROMA,NFPLEV), ZALPH (KPROMA,NFPLEV)
REAL_B :: ZRTGR (KPROMA,NFPLEV), ZRPRE (KPROMA,NFPLEV)
REAL_B :: ZRPP  (KPROMA,NFPLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEVM, JL, JLEV, JLEVP, JROF


!     ------------------------------------------------------------------

!*       1.    COMPUTE PRESSURES IN OUTPUT ETA SYSTEM
!              --------------------------------------


IF (KLOSP == 0) THEN
  DO JROF=KSTART,KPROF
    ZPRESH(JROF,NFPLEV)=EXP(PSPT0(JROF))
  ENDDO
ELSE
  DO JROF=KSTART,KPROF
    ZPRESH(JROF,NFPLEV)=PSPT0(JROF)
  ENDDO
ENDIF
DO JLEV=1,NFPLEV
  ZVDELB(JLEV)=FPVBH(JLEV)-FPVBH(JLEV-1)
  ZVC(JLEV)=FPVALH(JLEV)*FPVBH(JLEV-1)-FPVALH(JLEV-1)*FPVBH(JLEV)
ENDDO
CALL GPPREH(KPROMA,KSTART,KPROF,NFPLEV,FPVALH,FPVBH,ZPRESH)
CALL GPXYB(KPROMA,KSTART,KPROF,NFPLEV,ZVDELB,ZVC,ZPRESH,&
           &ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)
CALL GPPREF(KPROMA,KSTART,KPROF,NFPLEV,FPVALH,FPVBH,ZALPH,ZPRESH,ZPRESF)

!*       2.    SELECT OUTPUT ETA LEVELS
!              ------------------------

DO JLEVP=1,KOPLEV
  ILEVM=INT(PXLEV(JLEVP))
  DO JL=KSTART,KPROF
    PPRES(JL,JLEVP)=ZPRESF(JL,ILEVM)
    PLNPRES(JL,JLEVP)=LOG(ZPRESF(JL,ILEVM))
    PPH(JL,JLEVP,1)=ZPRESH(JL,ILEVM)
    PPH(JL,JLEVP,0)=ZPRESH(JL,ILEVM-1)
  ENDDO
ENDDO

RETURN
END SUBROUTINE PPLETA
