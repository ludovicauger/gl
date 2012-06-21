SUBROUTINE PMOPAD(PREF,POROG,PSOL,TPP,PTF,PSOL5,PTF5)

!      *PMOPAD*  - Simple post processing operator
!                  use in the Local Predictability Model. (Adjoint)

!     Purpose.
!     --------
!           Post processing operator for local predictability model.
!                       (Adjoint)

!     Interface.
!     ----------
!        *CALL* *PMOPAD(PREF,POROG,PSOL,TPP,PTF,PSOL5,PTF5)*

!        Explicit arguments :   PREF          : Standard pressure level   (input)
!        --------------------   POROG         : Surface geopotentiel      (input)
!                               PSOL          : Surface pressure          (input)
!                               PTF(0:NFLEVG) : Temperature on full level (input)
!                               PTT           : Post process temperature  (output
!                               PSOL5         : Surface pressure (Trajec) (input
!                               PTF5(0:NFLEVG): Temperature on full level (input

!        Implicit arguments :
!        --------------------
!        PARDIM
!        YOMDIM
!        YOMGEM

!     Method.
!     -------
!        1 ---------> Compute trajectory (like PMOP)
!        2 ---------> Adjoint post processing

!     Externals.         GPPREH  : Compute half level pressure
!     ----------         GPXYB   :
!                        GPPREF  : Compute full level pressure
!                        PPINIT  :
!                        CTSTAR  :
!                        GPPREHAD
!                        GPXYBAD
!                        GPPREFAD
!                        PPINITAD
!                        CTSTARAD
!                        PPTAD


!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Yves Bouteloup  *Meteo-France*

!     Modifications.
!     --------------
!        Original   : 94-09-30
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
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
REAL_B :: PSOL5
REAL_B :: TPP




LOGICAL LLBELO,LLBELS,LLBLES,LLBLOW

REAL_B :: ZPRESH(0:NFLEVG),ZPRESF(NFLEVG)
REAL_B :: ZDELP(NFLEVG),ZRDELP(NFLEVG),ZLNPR(NFLEVG),ZALPH(NFLEVG)
REAL_B :: ZRTGR(NFLEVG),ZRPRES(NFLEVG),ZRPP(NFLEVG)
REAL_B :: ZRXP(0:NFLEVG,NPPM),ZRXPD(0:NFLEVG,NPPM)
REAL_B :: PTF(0:NFLEVG)
REAL_B :: ZPRESH5(0:NFLEVG),ZPRESF5(NFLEVG),ZALPH5(NFLEVG)
REAL_B :: ZDELP5(NFLEVG),ZRDELP5(NFLEVG),ZLNPR5(NFLEVG)
REAL_B :: ZRTGR5(NFLEVG),ZRPRES5(NFLEVG),ZRPP5(NFLEVG)
REAL_B :: ZRXP5(0:NFLEVG,NPPM),ZRXPD5(0:NFLEVG,NPPM)
REAL_B :: PTF5(0:NFLEVG)

INTEGER_M :: ILEVB(NPPM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, INPP, JLEV, JPPM

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEXTR

!     LOCAL REAL SCALARS
REAL_B :: ZT0, ZT05, ZTSURF, ZTSURF5



!        On commence par construire la trajectoire


ZPRESH5(NFLEVG)=PSOL5
CALL GPPREH(1,1,1,NFLEVG,VAH,VBH,ZPRESH5)
CALL GPXYB(1,1,1,NFLEVG,VDELB,VC &
    &,ZPRESH5,ZDELP5,ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5 &
    &,ZRPRES5,ZRPP5)
CALL GPPREF(1,1,1,NFLEVG,VAH,VBH,ZALPH5,ZPRESH5,ZPRESF5)
CALL PPINIT(1,1,1,NFLEVG,ZPRESH5,ZPRESF5,ZRXP5,ZRXPD5)
CALL CTSTAR(1,1,1,PTF5(NLEXTRAP),ZPRESH5(NFLEVG),ZPRESF5(NLEXTRAP)&
           &,POROG,ZTSURF5,ZT05)

DO JLEV=1,NFLEVG
  ZPRESH(JLEV)=_ZERO_
  ZPRESF(JLEV)=_ZERO_
  ZALPH(JLEV)=_ZERO_
  ZDELP(JLEV)=_ZERO_
  ZRDELP(JLEV)=_ZERO_
  ZLNPR(JLEV)=_ZERO_
  ZRTGR(JLEV)=_ZERO_
  ZRPRES(JLEV)=_ZERO_
  ZRPP(JLEV)=_ZERO_
ENDDO
ZPRESH(0)=_ZERO_
DO JPPM=1,NPPM
  DO JLEV=0,NFLEVG
    ZRXP(JLEV,JPPM)=_ZERO_
    ZRXPD(JLEV,JPPM)=_ZERO_
  ENDDO
ENDDO

!       On cherche le niveau immediatement dessous

ILEV=0
200 ILEV=ILEV+1
IF (ZPRESF5(ILEV) < PREF) GOTO 200
DO INPP=1,NPPM
  ILEVB(INPP)=ILEV
ENDDO
LLBELO=.FALSE.
LLBELS=.FALSE.
LLBLOW=.FALSE.
LLBLES=.FALSE.
LLEXTR=.FALSE.
CALL PPTAD(1,1,1,NFLEVG,1,1,ILEVB,&
               &PREF,POROG,LLBELO,LLBELS,LLBLOW,LLBLES,LLEXTR,&
               &ZRXP,ZRXPD,ZTSURF,ZT0,&
               &PTF,TPP,&
               &ZRXP5,ZRXPD5,ZTSURF5,ZT05,PTF5)

CALL CTSTARAD(1,1,1,PTF(NLEXTRAP),ZPRESH(NFLEVG),ZPRESF(NLEXTRAP)&
           &,POROG,ZTSURF,ZT0 &
           &,PTF5(NLEXTRAP),ZPRESH5(NFLEVG),ZPRESF5(NLEXTRAP))

CALL PPINITAD(1,1,1,NFLEVG,ZPRESH,ZPRESF,ZRXP,ZRXPD,ZPRESH5,ZPRESF5,ZRXP5)

CALL GPPREFAD(1,1,1,NFLEVG,VAH,VBH &
                 &,ZALPH,ZPRESH,ZPRESF &
                 &,ZALPH5,ZPRESH5,ZPRESF5)

CALL GPXYBAD(1,1,1,NFLEVG,VDELB,VC &
    &,ZPRESH,ZDELP,ZRDELP,ZLNPR,ZALPH,ZRTGR &
    &,ZRPRES,ZRPP &
    &,ZPRESH5,ZDELP5,ZRDELP5,ZLNPR5,ZRPRES5,ZRPP5)

CALL GPPREHAD(1,1,1,NFLEVG,VAH,VBH,ZPRESH)
PSOL=ZPRESH(NFLEVG)


RETURN
END SUBROUTINE PMOPAD
