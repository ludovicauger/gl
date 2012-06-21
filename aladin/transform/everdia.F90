SUBROUTINE EVERDIA(KPROMA,KSTART,KPROF &
    &,PUT0,PVT0,PDIVT0,PVVEL,PGPHL,PGPHM &
    &,PLNPR,PALPH,PRT0,PKAP &
    &,PVERD)

!**** *EVERDIA* - vertical divergence diagnostics in hydrostatic dynamics

!     Purpose.
!     --------
!           To diagnose vertical divergency in a hydrostatic version of
!           dynamics.

!**   Interface.
!     ----------
!        *CALL* *EVERDIA(

!        Explicit arguments :
!        --------------------


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MRE*

!     Modifications.
!     --------------
!        Original : 94-01-28
!        Modified:  97-06-24 J.Boutahar (FULL-POS NH)
!        Modified:  98-12-04 L. Gerard: unused args for GPHLUV
!             requires to check LVSLWBC
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LVSLWBC


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

CHARACTER(LEN=6) :: CLLOCK


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
REAL_B :: PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
REAL_B :: PDIVT0(KPROMA,NFLEVG)
REAL_B :: PVVEL (KPROMA,NFLEVG)

REAL_B :: PGPHL (KPROMA,0:NFLEVG), PGPHM (KPROMA,0:NFLEVG)

REAL_B :: PLNPR (KPROMA,NFLEVG), PALPH (KPROMA,NFLEVG)
REAL_B :: PRT0  (KPROMA,NFLEVG), PKAP  (KPROMA,NFLEVG)

REAL_B :: PVERD (KPROMA,NFLEVG)

REAL_B :: ZD3X0 (KPROMA,NFLEVG)

REAL_B :: ZOMG  (KPROMA,NFLEVG)

REAL_B :: ZLHU  (KPROMA,0:NFLEVG), ZLHV(KPROMA,0:NFLEVG)
REAL_B :: ZWWW  (KPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZCVCP, ZDELF0, ZDUM




!     ------------------------------------------------------------------
CLLOCK='GPHLWI'
CALL GPHLWI(KPROMA,KSTART,KPROF,PLNPR,PALPH,ZWWW,CLLOCK)

! Use of GPHLUV with limited to 8 first args:
IF (LVSLWBC) CALL ABOR1('EVERDIA - LVSLWBC=.TRUE. NOT SUPPORTED')
ZDUM=_ZERO_
CLLOCK='GPHLUV'
CALL GPHLUV(KPROMA,KSTART,KPROF,PUT0,PVT0,&
           &ZLHU,ZLHV,ZWWW,&
           &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
           &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,CLLOCK)

!*       1.    X - Term
!              -----------------------------


!*       1.2 Prepare 3 Dimensional Divergence


DO JLEV = 1, NFLEVG
  DO JROF = KSTART, KPROF

    ZDELF0 = PLNPR(JROF,JLEV)*PRT0(JROF,JLEV)

!* term X

    ZD3X0(JROF,JLEV)=((ZLHU(JROF,JLEV)-PUT0(JROF,JLEV))&
     &*PGPHL(JROF,JLEV)&
     &+(ZLHV(JROF,JLEV)-PVT0(JROF,JLEV))*PGPHM(JROF,JLEV)&
     &+(PUT0(JROF,JLEV)-ZLHU(JROF,JLEV-1))*PGPHL(JROF,JLEV-1)&
     &+(PVT0(JROF,JLEV)-ZLHV(JROF,JLEV-1))*PGPHM(JROF,JLEV-1))&
     &/ZDELF0

  ENDDO
ENDDO


!     ------------------------------------------------------------------

!*       2.    OMEGA TERM
!              ----------


DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    ZCVCP = _ONE_-PKAP(JROF,JLEV)
    ZOMG(JROF,JLEV)=(_ONE_-PKAP(JROF,JLEV))*PVVEL(JROF,JLEV)
  ENDDO
ENDDO


!     ------------------------------------------------------------------

!*       3.    FINAL CALCULATION.
!              ------------------


DO JLEV=1,NFLEVG
  DO JROF=KSTART,KPROF
    PVERD(JROF,JLEV)=-PDIVT0(JROF,JLEV)-ZD3X0(JROF,JLEV)-ZOMG  (JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EVERDIA
