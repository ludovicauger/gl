SUBROUTINE PMOP(PREF,POROG,PSOL,TPP,PTF)



!      *PMOP*  - Simple post processing operator
!                used in the Local Predictability Model.

!     Purpose.
!     --------
!           Post processing operator for local predictability model.

!     Interface.
!     ----------
!        *CALL* *PMOP(PREF,POROG,PSOL,TPP,PTF)*

!        Explicit arguments :  PREF          : Standard pressure level   (input)
!        --------------------  POROG         : Surface geopotentiel      (input)
!                              PSOL          : Surface pressure          (input)
!                              PTF(0:NFLEVG) : Temperature on full level (input)
!                              PTT           : Post process temperature  (output

!        Implicit arguments :
!        --------------------
!        PARDIM
!        YOMDIM
!        YOMGEM

!     Method.
!     -------
!        See documentation :
!             Forecast of operationel forecast skill with the adjoint
!             of a primitive equation model (MWR, Vol. 125, No 11 2984-2997)
!

!     Externals.         GPPREH  : Compute half level pressure
!     ----------         GPXYB   :
!                        GPPREF  : Compute full level pressure
!                        PPINIT  :
!                        CTSTAR  :
!                        PPT     : Post process temperature


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup  *Meteo-France*

!     Modifications.
!     --------------
!        Original    : 94-09-30
!        Y.Bouteloup : 97-10-15 Remplacement de PPT par PPT_OLD avec
!                               les changements d'arguments adaptes

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPPM
USE YOMSTA   , ONLY : NLEXTRAP
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB


IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: POROG
REAL_B :: PREF
REAL_B :: PSOL
REAL_B :: TPP




LOGICAL LLBELO,LLBELS,LLBLES,LLBLOW

REAL_B :: ZPRESH(0:NFLEVG),ZPRESF(NFLEVG)
REAL_B :: ZDELP(NFLEVG),ZRDELP(NFLEVG),ZLNPR(NFLEVG),ZALPH(NFLEVG)
REAL_B :: ZRTGR(NFLEVG),ZRPRES(NFLEVG),ZRPP(NFLEVG)
REAL_B :: ZRXP(0:NFLEVG,NPPM),ZRXPD(0:NFLEVG,NPPM)
REAL_B :: PTF(0:NFLEVG)

INTEGER_M :: ILEVB(NPPM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, INPP

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEXTR

!     LOCAL REAL SCALARS
REAL_B :: ZT0, ZTSURF, ZLNPRES, ZR0


ZPRESH(NFLEVG)=PSOL


CALL GPPREH(1,1,1,NFLEVG,VAH,VBH,ZPRESH)

CALL GPXYB(1,1,1,NFLEVG,VDELB,VC &
    &,ZPRESH,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR &
    &,ZRPRES,ZRPP)

CALL GPPREF(1,1,1,NFLEVG,VAH,VBH,ZALPH,ZPRESH,ZPRESF)

CALL PPINIT(1,1,1,NFLEVG,ZPRESH,ZPRESF,ZRXP,ZRXPD)

CALL CTSTAR(1,1,1,PTF(NLEXTRAP),ZPRESH(NFLEVG),ZPRESF(NLEXTRAP)&
           &,POROG,ZTSURF,ZT0)



!       Looking for the level just below reference pressure



ILEV=0
200 ILEV=ILEV+1
IF (ILEV > NFLEVG) GOTO 300
IF (ZPRESF(ILEV) < PREF) GOTO 200
300 CONTINUE
DO INPP=1,NPPM
  ILEVB(INPP)=ILEV
ENDDO
IF (ILEV <= NFLEVG) THEN
  LLBELO=.FALSE.
  LLBELS=.FALSE.
  LLBLES=.FALSE.
  LLBLOW=.FALSE.
  LLEXTR=.FALSE.
ELSE
  LLBELO=.TRUE.
  LLBLOW=.TRUE.
  IF (PREF > PSOL) THEN
    LLBELS=.TRUE.
    LLBLES=.TRUE.
  ELSE
    LLBELS=.FALSE.
    LLBLES=.FALSE.
  ENDIF
  LLEXTR=.TRUE.
ENDIF
!
!  The two variables ZLNPRES and ZR0 are dummy argument of PPT_OLD
!  but they are not used inside the routine ! (very clean isn't it ?)
!                
ZLNPRES=0.
ZR0=0.                 
CALL PPT_OLD(1,1,1,NFLEVG,1,1,ILEVB,&
               &PREF,ZLNPRES,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,&
               &POROG,ZRXP,ZRXPD,ZTSURF,ZT0,ZR0,&
               &PTF,TPP)
!
RETURN
END SUBROUTINE PMOP
