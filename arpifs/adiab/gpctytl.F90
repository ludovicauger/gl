SUBROUTINE GPCTYTL(KPROMA,KSTART,KPROF,KFLEV,PVDELB,PVBH &
  &,PU,PV,PD &
  &,PDELP,PRDELP,PLNPR,PALPH,PRTGR,PSPL,PSPM &
  &,PEVEL,PVVEL,PSDIV,PDIVDP,PRPREF &
  &,PU5,PV5,PD5 &
  &,PDELP5,PRDELP5,PLNPR5,PALPH5,PRTGR5,PSPL5,PSPM5 &
  &,PSDIV5,PRPREF5)

!**** *GPCTYTL* - Computes vertical velocities, tangent linear

!     Purpose.
!     --------
!           COMPUTES VERTICAL VELOCITIES,TANGENT LINEAR

!**   Interface.
!     ----------
!        *CALL* *GPCTYTL(...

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
!     PDIVDP(KPROMA,KFLEV) : DIVERGENCE (V x DELTA P)
!     PRPREF(KPROMA,KFLEV)  :  INVERSE OF FULL LEVEL PRESSURE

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
!        A. Untch: 2000-11 . Vertical finite elements
!     ------------------------------------------------------------------



#include "tsmbkind.h"

USE YOMCVER  , ONLY : LVERTFE
USE YOMGEM   , ONLY : VBF,  VRDETAH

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
REAL_B :: PRPREF(KPROMA,KFLEV)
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
REAL_B :: PRPREF5(KPROMA,KFLEV)

!     ------------------------------------------------------------------
!     === LOCAL ARRAYS ===
!          ZVP(KPROMA,KFLEV)     : V.GRAD(PS)
REAL_B :: ZVP(KPROMA,KFLEV)
REAL_B :: ZVP5(KPROMA,KFLEV)
REAL_B :: ZSDIV(KPROMA,KFLEV)
REAL_B :: ZPSDIV(KPROMA,KFLEV+1)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     ------------------------------------------------------------------

!*      51.    COMPUTES V.GRAD(PS).TRAJECTORY
!              --------------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZVP5(JROF,JLEV)= PU5(JROF,JLEV)*PSPL5(JROF)+PV5(JROF,JLEV)*PSPM5(JROF)
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*      1.    COMPUTES V.GRAD(PS).
!              --------------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZVP(JROF,JLEV)= PU(JROF,JLEV)*PSPL5(JROF)&
     &+PU5(JROF,JLEV)*PSPL(JROF)&
     &+PV(JROF,JLEV)*PSPM5(JROF)&
     &+PV5(JROF,JLEV)*PSPM(JROF)
  ENDDO
ENDDO
!     ------------------------------------------------------------------

!*       2.    SUM DIVERGENCE.
!              ---------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PDIVDP(JROF,JLEV)= PD(JROF,JLEV)*PDELP5(JROF,JLEV)&
     &+PD5(JROF,JLEV)*PDELP(JROF,JLEV)&
     &+PVDELB(JLEV)*ZVP(JROF,JLEV)
  ENDDO
ENDDO

DO JROF=KSTART,KPROF
  PSDIV(JROF,0)=_ZERO_
ENDDO

IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      ZSDIV(JROF,JLEV)=PDIVDP(JROF,JLEV)*VRDETAH(JLEV)
    ENDDO
  ENDDO
  CALL VERINT(KPROMA,KSTART,KPROF,KFLEV,ZSDIV,ZPSDIV,0)
  DO JLEV=1,KFLEV
    PSDIV(KSTART:KPROF,JLEV)=ZPSDIV(KSTART:KPROF,JLEV)
  ENDDO
ELSE
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PSDIV(JROF,JLEV)=PSDIV(JROF,JLEV-1) + PDIVDP(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       3.    ETADOT DP/DETA.
!              ---------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    IF(LVERTFE) THEN
      PEVEL(JROF,JLEV)=VBF(JLEV)*ZPSDIV(JROF,KFLEV+1)&
         &-PSDIV(JROF,JLEV)
    ELSE
      PEVEL(JROF,JLEV)=PVBH(JLEV)*PSDIV(JROF,KFLEV)&
         &-PSDIV(JROF,JLEV) 
    ENDIF
  ENDDO
ENDDO
DO JROF=KSTART,KPROF
  PEVEL(JROF,0    )=_ZERO_
  IF(.NOT.LVERTFE) PEVEL(JROF,KFLEV)=_ZERO_
ENDDO
!     ------------------------------------------------------------------

!*       4.    W/P.
!              ----
IF(LVERTFE) THEN
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PVVEL(JROF,JLEV)=(-PSDIV(JROF,JLEV)&
         &+VBF(JLEV)*ZVP(JROF,JLEV))*PRPREF5(JROF,JLEV)&
                     &+(-PSDIV5(JROF,JLEV)&
         &+VBF(JLEV)*ZVP5(JROF,JLEV))*PRPREF(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF
      PVVEL(JROF,JLEV)=+PRTGR(JROF,JLEV)*ZVP5(JROF,JLEV)&
       &+PRTGR5(JROF,JLEV)*ZVP(JROF,JLEV)&
       &-PRDELP5(JROF,JLEV)*PSDIV5(JROF,JLEV-1)*PLNPR(JROF,JLEV)&
       &-PRDELP5(JROF,JLEV)*PSDIV(JROF,JLEV-1)*PLNPR5(JROF,JLEV)&
       &-PRDELP(JROF,JLEV)*PSDIV5(JROF,JLEV-1)*PLNPR5(JROF,JLEV)&
       &-PRDELP5(JROF,JLEV)*PALPH5(JROF,JLEV)*PVDELB(JLEV)*ZVP(JROF,&
       &JLEV)&
       &-PRDELP5(JROF,JLEV)*PALPH(JROF,JLEV)*PVDELB(JLEV)*ZVP5(JROF,&
       &JLEV)&
       &-PRDELP(JROF,JLEV)*PALPH5(JROF,JLEV)*PVDELB(JLEV)*ZVP5(JROF,&
       &JLEV)&
       &-PALPH5(JROF,JLEV)*PD(JROF,JLEV)&
       &-PALPH(JROF,JLEV)*PD5(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPCTYTL


