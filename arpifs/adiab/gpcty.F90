SUBROUTINE GPCTY(KPROMA,KSTART,KPROF,KFLEV,PVDELB,PVBH &
  &,PU,PV,PD,PEVT,LDRUBC &
  &,PDELP,PRDELP,PLNPR,PALPH,PRTGR,PSPL,PSPM &
  &,PEVEL,PVVEL,PSDIV,PDIVDP)

!**** *GPCTY* - Computes vertical velocities.

!     Purpose.
!     --------
!           COMPUTES VERTICAL VELOCITIES

!**   Interface.
!     ----------
!        *CALL* *GPCTY(...)

!        Explicit arguments :
!        --------------------
!     KPROMA :  dimensioning
!     KSTART :  start of work
!     KPROF  :  depth of work
!     KFLEV     : vert. dimensioning
!     PVDELB(KFLEV)     :  delta B's
!     PVBH(0:KFLEV)     :        B's
!     PU(KPROMA,KFLEV)     :  U COMPONENT OF THE WIND
!     PV(KPROMA,KFLEV)     :  V COMPONENT OF THE WIND
!     PD(KPROMA,KFLEV)     :  DIVERGENCE OF THE WIND
!     PEVT(KPROMA)         :  ETA DOT D P/D ETA AT THE TOP
!     PDELP(KPROMA,KFLEV)   :  PRESSURE DIFFERENCE ACROSS LAYERS
!     PRDELP(KPROMA,KFLEV)  :  THEIR INVERSE
!     PLNPR(KPROMA,KFLEV)   :  LOG OF RATIO OF PRESSURE
!     PALPH(KPROMA,KFLEV)   :  FOR HYDROSTATICS
!     PRTGR(KPROMA,KFLEV)   :  FOR PRES. GRAD. TERM AND ENE. CONV.
!     PSPL(KPROMA)          :  PRESSURE  E-O DERIVATIVE
!     PSPM(KPROMA)          :  PRESSURE  N-S DERIVATIVE
!     PEVEL(KPROMA,0:KFLEV) :  ETADOT DP/DETA
!     PVVEL(KPROMA,KFLEV)   :  (W/P)
!     PSDIV(KPROMA,0:KFLEV) :  SUM OF DIVERGENCE
!     PDIVDP(KPROMA,KFLEV)  : DIVERGENCE.( V X DELTA P )

!        Implicit arguments :   None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.    None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modification : 89-11 (Yves Bouteloup *EERM/CRMD*)
!                       Variable mesh
!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

!     DUMMY LOGICAL SCALARS
LOGICAL LDRUBC


!     ------------------------------------------------------------------
REAL_B :: PVDELB(KFLEV)
REAL_B :: PVBH(0:KFLEV)
REAL_B :: PU(KPROMA,KFLEV)
REAL_B :: PV(KPROMA,KFLEV)
REAL_B :: PD(KPROMA,KFLEV)
REAL_B :: PDELP(KPROMA,KFLEV)
REAL_B :: PRDELP(KPROMA,KFLEV)
REAL_B :: PLNPR(KPROMA,KFLEV)
REAL_B :: PALPH(KPROMA,KFLEV)
REAL_B :: PRTGR(KPROMA,KFLEV)
REAL_B :: PSPL(KPROMA)
REAL_B :: PSPM(KPROMA)
REAL_B :: PEVEL(KPROMA,0:KFLEV)
REAL_B :: PVVEL(KPROMA,KFLEV)
REAL_B :: PEVT(KPROMA)
REAL_B :: PSDIV(KPROMA,0:KFLEV)
REAL_B :: PDIVDP(KPROMA,KFLEV)

!     ------------------------------------------------------------------
!     === LOCAL ARRAYS ===
!          ZVP(KPROMA,KFLEV)     : V.GRAD(PS)
REAL_B :: ZVP(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     ------------------------------------------------------------------

!*       1.    COMPUTES V.GRAD(PS).
!              --------------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZVP(JROF,JLEV)=PU(JROF,JLEV)*PSPL(JROF)+PV(JROF,JLEV)*PSPM(JROF)
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*       2.    SUM DIVERGENCE.
!              ---------------

DO JROF=KSTART,KPROF
  PSDIV(JROF,0)=_ZERO_
ENDDO

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PDIVDP(JROF,JLEV) =&
     &PD(JROF,JLEV)*PDELP(JROF,JLEV)+ PVDELB(JLEV)*ZVP(JROF,JLEV)
    PSDIV(JROF,JLEV)=PSDIV(JROF,JLEV-1) + PDIVDP(JROF,JLEV)
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*       3.    ETADOT DP/DETA.
!              ---------------

DO JLEV=1,KFLEV-1
  DO JROF=KSTART,KPROF
    IF(LDRUBC) THEN
      PEVEL(JROF,JLEV)=PVBH(JLEV)*PSDIV(JROF,KFLEV)-PSDIV(JROF,JLEV)&
       &+ (_ONE_-PVBH(JLEV))*PEVT(JROF)
    ELSE
      PEVEL(JROF,JLEV)=PVBH(JLEV)*PSDIV(JROF,KFLEV)-PSDIV(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO
DO JROF=KSTART,KPROF
  IF(LDRUBC) THEN
    PEVEL(JROF,0    )=PEVT(JROF)
  ELSE
    PEVEL(JROF,0    )=_ZERO_
  ENDIF
  PEVEL(JROF,KFLEV)=_ZERO_
ENDDO
!     ------------------------------------------------------------------

!*       4.    W/P.
!              ----

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    IF(LDRUBC) THEN
      PVVEL(JROF,JLEV)=+PRTGR(JROF,JLEV)*ZVP(JROF,JLEV)&
       &-PRDELP(JROF,JLEV)*PSDIV(JROF,JLEV-1)*PLNPR(JROF,JLEV)&
       &-PRDELP(JROF,JLEV)*PALPH(JROF,JLEV)*PVDELB(JLEV)*ZVP(JROF,&
       &JLEV)&
       &-PALPH(JROF,JLEV)*PD(JROF,JLEV) + PEVT(JROF)&
       &*PRDELP(JROF,JLEV)*PLNPR(JROF,JLEV)          
    ELSE
      PVVEL(JROF,JLEV)=+PRTGR(JROF,JLEV)*ZVP(JROF,JLEV)&
       &-PRDELP(JROF,JLEV)*PSDIV(JROF,JLEV-1)*PLNPR(JROF,JLEV)&
       &-PRDELP(JROF,JLEV)*PALPH(JROF,JLEV)*PVDELB(JLEV)*ZVP(JROF,&
       &JLEV)&
       &-PALPH(JROF,JLEV)*PD(JROF,JLEV)
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPCTY



