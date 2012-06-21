SUBROUTINE GPGEOTOP(KST,KEND,POROG,PT,PQ,PL,PI,PSP,PGEOTOP)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA   ,NFLEVG
USE YOMDYN   , ONLY : NLOSP
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB

#ifdef DOC

!**** *GPGEOTOP* - Compute model geopotential on top of the atmosphere

!     Purpose.
!     --------
!        To compute the model geopotential on top of the atmosphere

!**   Interface.
!     ----------
!        *CALL* *GPGEOTOP(KINDPP)

!        Explicit arguments :
!        --------------------
!          KST     : start index of computation in row
!          KEND    : end index of computation in row
!          POROG   : surface geopotential
!          PT      : temperature
!          PQ      : humidity
!          PL      : liquid water
!          PI      : ice
!          PSP     : surface pressure
!          PGEOTOP : geopotential on top of the atmosphere


!        Implicit arguments :  See modules above
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      None.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------
!        Original : 99-04-07
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KST, KEND
REAL_B,    INTENT(IN)  :: POROG(NPROMA), PSP(NPROMA)
REAL_B,    INTENT(IN)  :: PT(NPROMA,NFLEVG), PQ(NPROMA,NFLEVG)
REAL_B,    INTENT(IN)  :: PL(NPROMA,NFLEVG), PI(NPROMA,NFLEVG)
REAL_B,    INTENT(OUT) :: PGEOTOP(NPROMA)

!     ZR     : R
!     ZLNPR  : Ln of ratio of pressure
!     ZALPH  : hydrostatics
!     ZPRESH : pressure, half levels
!     ZGEOPH : geopotential, half levels

REAL_B :: ZR(NPROMA,NFLEVG), ZLNPR(NPROMA,NFLEVG), ZALPH(NPROMA,NFLEVG)
REAL_B :: ZGEOPH(NPROMA,0:NFLEVG), ZPRESH(NPROMA,0:NFLEVG)

!     Working arrays :

REAL_B :: ZDELP (NPROMA,NFLEVG), ZRDELP(NPROMA,NFLEVG)
REAL_B :: ZRPRE (NPROMA,NFLEVG), ZRPP  (NPROMA,NFLEVG)
REAL_B :: ZRTGR (NPROMA,NFLEVG), ZKAP  (NPROMA,NFLEVG)
REAL_B :: ZCP   (NPROMA,NFLEVG), ZGEOPF(NPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JROF

!     ------------------------------------------------------------------

!*       1.    COMPUTE R
!              ---------

CALL GPRCP(NPROMA,KST,KEND,NFLEVG,PQ,PI,PL,ZCP,ZR,ZKAP)


!*       2.    PRESSURES AND ARRAYS RELATED TO HYBRID COORDINATE
!              -------------------------------------------------

IF (NLOSP == 0) THEN
  DO JROF = KST, KEND
    ZPRESH(JROF,NFLEVG) = EXP(PSP(JROF))
  ENDDO
ELSE
  DO JROF = KST, KEND
    ZPRESH(JROF,NFLEVG) = PSP(JROF)
  ENDDO
ENDIF
CALL GPPREH(NPROMA,KST,KEND,NFLEVG,VAH,VBH,ZPRESH)
CALL GPXYB(NPROMA,KST,KEND,NFLEVG,VDELB,VC,ZPRESH,ZDELP,ZRDELP,&
 &ZLNPR,ZALPH,ZRTGR,ZRPRE,ZRPP)


!*       3.    GEOPOTENTIALS
!              -------------

DO JROF = KST, KEND
  ZGEOPH(JROF,NFLEVG)=POROG(JROF)
ENDDO
CALL GPGEO(NPROMA,KST,KEND,NFLEVG,ZGEOPH,ZGEOPF,PT,ZR,ZLNPR,ZALPH)
DO JROF = KST, KEND
  PGEOTOP(JROF)=ZGEOPH(JROF,0)
ENDDO

RETURN
END SUBROUTINE GPGEOTOP
