SUBROUTINE GPCTY(KPROMA,KSTART,KPROF,KFLEV,PVDELB,PVBH &
  &,PU,PV,PD,PEVT,LDRUBC &
  &,PDELP,PRDELP,PLNPR,PALPH,PRTGR,PSPL,PSPM &
  &,PEVEL,PVVEL,PSDIV,PSDVBC,PDIVDP)

!**** *GPCTY* - Computes vertical velocities.

!     Purpose.
!     --------
!           COMPUTES VERTICAL VELOCITIES

!**   Interface.
!     ----------
!        *CALL* *GPCTY(...)

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          KPROMA                : horizontal dimensioning
!          KSTART                : start of work
!          KPROF                 : depth of work
!          KFLEV                 : number of layers
!          PVDELB(KFLEV)         : delta B's
!          PVBH(0:KFLEV)         : B's
!          PU(KPROMA,KFLEV)      : U component of the wind
!          PV(KPROMA,KFLEV)      : V component of the wind
!          PD(KPROMA,KFLEV)      : divergence of the wind
!          PEVT(KPROMA)          : (ETA DOT (D P)/(D ETA)) at the top
!          LDRUBC                : Upper boundary condition switch
!          PDELP(KPROMA,KFLEV)   : pressure difference across layers
!          PRDELP(KPROMA,KFLEV)  : inverse of PDELP
!          PLNPR(KPROMA,KFLEV)   : logarithm of ratio of pressure
!          PALPH(KPROMA,KFLEV)   : term 'alpha' for hydrostatic model
!          PRTGR(KPROMA,KFLEV)   : pressure gradient term
!          PSPL(KPROMA)          : pressure  zonal derivative
!          PSPM(KPROMA)          : pressure meridian derivative

!        * OUTPUT:
!          PEVEL(KPROMA,0:KFLEV) : (ETA DOT (D P)/(D ETA))
!          PVVEL(KPROMA,KFLEV)   : (omega/pressure)
!          PSDIV(KPROMA,0:KFLEV) : vertical integral of divergence
!                                  without the "lrubc" contribution.
!          PSDVBC(KPROMA,0:KFLEV): vertical integral of divergence
!                                  with the "lrubc" contribution.
!          PDIVDP(KPROMA,KFLEV)  : DIVERGENCE.( V X DELTA P )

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
!        Modification by K. YESSAD (NOV 1999):
!         - additional dummy argument 'PSDVBC'.
!         - cleaning in comments and declarations.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


! * INPUT:
INTEGER_M,INTENT(IN)  :: KPROMA
INTEGER_M,INTENT(IN)  :: KSTART
INTEGER_M,INTENT(IN)  :: KPROF
INTEGER_M,INTENT(IN)  :: KFLEV
REAL_B,INTENT(IN)     :: PVDELB(KFLEV)
REAL_B,INTENT(IN)     :: PVBH(0:KFLEV)
REAL_B,INTENT(IN)     :: PU(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PV(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PD(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PEVT(KPROMA)
LOGICAL,INTENT(IN)    :: LDRUBC
REAL_B,INTENT(IN)     :: PDELP(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PRDELP(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PLNPR(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PALPH(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PRTGR(KPROMA,KFLEV)
REAL_B,INTENT(IN)     :: PSPL(KPROMA)
REAL_B,INTENT(IN)     :: PSPM(KPROMA)

! * OUTPUT:
REAL_B,INTENT(OUT)    :: PEVEL(KPROMA,0:KFLEV)
REAL_B,INTENT(OUT)    :: PVVEL(KPROMA,KFLEV)
REAL_B,INTENT(OUT)    :: PSDIV(KPROMA,0:KFLEV)
REAL_B,INTENT(OUT)    :: PSDVBC(KPROMA,0:KFLEV)
REAL_B,INTENT(OUT)    :: PDIVDP(KPROMA,KFLEV)

! * LOCAL REAL ARRAYS
REAL_B :: ZVP(KPROMA,KFLEV)

! * LOCAL INTEGER SCALARS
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
IF (LDRUBC) THEN
  DO JLEV=0,KFLEV
    PSDVBC(KSTART:KPROF,JLEV)=PSDIV(KSTART:KPROF,JLEV) &
     & -PEVT(KSTART:KPROF)*PVBH(JLEV)
  ENDDO
ELSE
  PSDVBC(KSTART:KPROF,0:KFLEV)=PSDIV(KSTART:KPROF,0:KFLEV)
ENDIF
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

