SUBROUTINE GPCTYAD(KPROMA,KSTART,KPROF,KFLEV,PVDELB,PVBH &
  &,PU,PV,PD &
  &,PDELP,PRDELP,PLNPR,PALPH,PRTGR,PSPL,PSPM &
  &,PEVEL,PVVEL,PSDIV,PDIVDP &
  &,PU5,PV5,PD5 &
  &,PDELP5,PRDELP5,PLNPR5,PALPH5,PRTGR5,PSPL5,PSPM5 &
  &,PSDIV5)

!**** *GPCTYAD* - Computes vertical velocities, adjoint

!     Purpose.
!     --------
!           COMPUTES VERTICAL VELOCITIES,ADJOINT

!**   Interface.
!     ----------
!        *CALL* *GPCTYAD(...

!        Explicit arguments :
!        --------------------
!     KPROMA                 : DIMENSIONING
!     KSTART                 : START OF THE PACKET
!     KPROF                  : DEPTH OF WORK
!     KFLEV                  : VERT. DIMENSIONING
!     PVDELB(KFLEV)          : RELATED TO VERT. COORDINATE
!     PVBH  (0:KFLEV)        :  "     "      "     "    "
!     PU(KPROMA,KFLEV)     :  CONTRAVARIANT U COMPONENT OF THE WIND
!     PV(KPROMA,KFLEV)     :  CONTRAVARIANT V COMPONENT OF THE WIND
!     PD(KPROMA,KFLEV)     :  DIVERGENCE OF THE WIND
!     PDELP(KPROMA,KFLEV)   :  PRESSURE DIFFERENCE ACROSS LAYERS
!     PRDELP(KPROMA,KFLEV)  :  THEIR INVERSE
!     PLNPR(KPROMA,KFLEV)   :  LOG OF RATIO OF PRESSURE
!     PALPH(KPROMA,KFLEV)   :  FOR HYDROSTATICS
!     PRTGR(KPROMA,KFLEV)   :  FOR PRES. GRAD. TERM AND ENE. CONV.
!     PSPL(KPROMA)          :  COVARIANT E-O DERIVATIVE
!     PSPM(KPROMA)          :  COVARIANT N-S DERIVATIVE
!     PEVEL(KPROMA,0:KFLEV) :  ETADOT DP/DETA
!     PVVEL(KPROMA,KFLEV)   :  (W/P)
!     PSDIV(KPROMA,0:KFLEV) :  SUM OF DIVERGENCE
!     PDIVDP(KPROMA, KFLEV) : DIVERGENCE (V x DELTA P)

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
!        Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD

!     Modifications.
!     --------------
!        Original : 89-12-12
!        J.N Thepaut: 92-04-08 . loop indexes (IO scheme)
!     ------------------------------------------------------------------



#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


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
REAL_B :: PSDIV(KPROMA,0:KFLEV)
REAL_B :: PDIVDP(KPROMA,KFLEV)
!     ------------------------------------------------------------------
REAL_B :: PU5(KPROMA,KFLEV)
REAL_B :: PV5(KPROMA,KFLEV)
REAL_B :: PD5(KPROMA,KFLEV)
REAL_B :: PDELP5(KPROMA,KFLEV)
REAL_B :: PRDELP5(KPROMA,KFLEV)
REAL_B :: PLNPR5(KPROMA,KFLEV)
REAL_B :: PALPH5(KPROMA,KFLEV)
REAL_B :: PRTGR5(KPROMA,KFLEV)
REAL_B :: PSPL5(KPROMA)
REAL_B :: PSPM5(KPROMA)
REAL_B :: PSDIV5(KPROMA,0:KFLEV)

!     ------------------------------------------------------------------
!     === LOCAL ARRAYS ===
!          ZVP(KPROMA,KFLEV)     : V.GRAD(PS)
REAL_B :: ZVP(KPROMA,KFLEV)
REAL_B :: ZVP5(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     ------------------------------------------------------------------

!*      51.    COMPUTES V.GRAD(PS).TRAJECTORY
!              AND INITIALIZES LOCAL ARRAYS
!              ------------------------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZVP (JROF,JLEV)= _ZERO_
    ZVP5(JROF,JLEV)= PU5(JROF,JLEV)*PSPL5(JROF)+PV5(JROF,JLEV)*PSPM5(JROF)
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*       4.    W/P.
!              ----

DO JLEV=KFLEV,1,-1
  DO JROF=KSTART,KPROF
    PALPH (JROF,JLEV  )= PALPH(JROF,JLEV)-PD5(JROF,JLEV)*PVVEL(JROF,JLEV)
    PD    (JROF,JLEV  )= PD(JROF,JLEV)-PALPH5(JROF,JLEV)*PVVEL(JROF,JLEV)
    PRDELP(JROF,JLEV  )= PRDELP(JROF,JLEV)-PVDELB(JLEV)*&
     &PALPH5(JROF,JLEV)*ZVP5(JROF,JLEV)*PVVEL(JROF,JLEV)
    PALPH (JROF,JLEV  )= PALPH(JROF,JLEV)-PVDELB(JLEV)*&
     &PRDELP5(JROF,JLEV)*ZVP5(JROF,JLEV)*PVVEL(JROF,JLEV)
    ZVP   (JROF,JLEV  )= ZVP(JROF,JLEV)-PVDELB(JLEV)*&
     &PRDELP5(JROF,JLEV)*PALPH5(JROF,JLEV)*PVVEL(JROF,JLEV)
    PRDELP(JROF,JLEV  )= PRDELP(JROF,JLEV)-PSDIV5(JROF,JLEV-1)*&
     &PLNPR5(JROF,JLEV)*PVVEL(JROF,JLEV)
    PSDIV (JROF,JLEV-1)= PSDIV(JROF,JLEV-1)-PRDELP5(JROF,JLEV)*&
     &PLNPR5(JROF,JLEV)*PVVEL(JROF,JLEV)
    PLNPR (JROF,JLEV  )= PLNPR(JROF,JLEV)-PRDELP5(JROF,JLEV)*&
     &PSDIV5(JROF,JLEV-1)*PVVEL(JROF,JLEV)
    ZVP   (JROF,JLEV  )= ZVP(JROF,JLEV)+PRTGR5(JROF,JLEV)*PVVEL(JROF,JLEV)
    PRTGR (JROF,JLEV  )= PRTGR(JROF,JLEV)+ZVP5(JROF,JLEV)*PVVEL(JROF,JLEV)
    PVVEL (JROF,JLEV  )= _ZERO_
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    ETADOT DP/DETA.
!              ---------------

DO JROF=KSTART,KPROF
  PEVEL(JROF,0    )= _ZERO_
  PEVEL(JROF,KFLEV)= _ZERO_
ENDDO
DO JLEV=1,KFLEV-1
  DO JROF=KSTART,KPROF
    PSDIV(JROF,KFLEV)= PSDIV(JROF,KFLEV)+PVBH(JLEV)*PEVEL(JROF,JLEV)
    PSDIV(JROF,JLEV )= PSDIV(JROF,JLEV)-PEVEL(JROF,JLEV)
    PEVEL(JROF,JLEV )= _ZERO_
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*       2.    SUM DIVERGENCE.
!              ---------------

DO JLEV=KFLEV,1,-1
  DO JROF=KSTART,KPROF
    PSDIV (JROF,JLEV-1)= PSDIV(JROF,JLEV-1)+PSDIV (JROF,JLEV)
    PDIVDP(JROF,JLEV  )= PDIVDP(JROF,JLEV)+PSDIV(JROF,JLEV)
    ZVP   (JROF,JLEV  )= ZVP(JROF,JLEV)+PVDELB(JLEV)*PDIVDP(JROF,JLEV)
    PSDIV (JROF,JLEV  )= _ZERO_
    PDELP (JROF,JLEV  )= PDELP(JROF,JLEV)+PD5(JROF,JLEV)*PDIVDP(JROF,JLEV)
    PD    (JROF,JLEV  )= PD(JROF,JLEV)+PDELP5(JROF,JLEV)*PDIVDP(JROF,JLEV)
    PDIVDP(JROF,JLEV  )= _ZERO_
  ENDDO
ENDDO
DO JROF=KSTART,KPROF
  PSDIV (JROF,0     )= _ZERO_
ENDDO

!     ------------------------------------------------------------------

!*      1.    COMPUTES V.GRAD(PS).
!              --------------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PSPM(JROF)     = PSPM(JROF)+PV5(JROF,JLEV)*ZVP(JROF,JLEV)
    PV  (JROF,JLEV)= PV(JROF,JLEV)+PSPM5(JROF)*ZVP(JROF,JLEV)
    PSPL(JROF)     = PSPL(JROF)+PU5(JROF,JLEV)*ZVP(JROF,JLEV)
    PU  (JROF,JLEV)= PU(JROF,JLEV)+PSPL5(JROF)*ZVP(JROF,JLEV)
    ZVP (JROF,JLEV)= _ZERO_
  ENDDO
ENDDO
!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPCTYAD



