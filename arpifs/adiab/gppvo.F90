SUBROUTINE GPPVO(KPROMA,KSTART,KPROF,KFLEV &
                &,PRESF,PRDELP,PKAP,PRCORI &
                &,PVOR,PU,PV,PT,PTM,PTL,PSP,PSPM,PSPL,PVO,PTETA)

!**** *GPPVO* - COMPUTES POTENTIAL VORTICITY AND POTENTIAL TEMPERATURE.

!     PURPOSE.
!     --------
!           COMPUTES POTENTIAL VORTICITY AND POTENTIAL TEMPERATURE

!**   INTERFACE.
!     ----------
!        *CALL* *GPPVO(KPROMA,KSTART,KPROF,KFLEV
!                     ,PRESF,PRDELP,PKAP,PRCORI
!                     ,PVOR,PU,PV,PT,PTM,PTL,PSP,PSPM,PSPL,PVO,PTETA)

!        EXPLICIT ARGUMENTS :
!        --------------------

!         KPROMA                - HORIZONTAL DIMENSIONING           (INPUT)
!         KSTART to KPROF       - DEPTH OF WORK                     (INPUT)
!         KFLEV                 - NUMBER OF LEVELS                  (INPUT)
!         PRESF(KPROMA,KFLEV)   - PRESSURE ON FULL LEVELS
!                                 PREVIOUSLY COMPUTED BY GPPRE      (INPUT)
!         PRDELP(KPROMA,KFLEV)  - 1./DELTA P ON FULL LEVELS,
!                                 PREVIOUSLY COMPUTED BY GPXYB      (INPUT)
!         PKAP(KPROMA,KFLEV)    - KAPPA, PREV. COMPUTED BY GPRCP    (INPUT)
!         PRCORI(KPROMA,KFLEV)  - CORIOLIS                          (INPUT)
!         PVOR(KPROMA,KFLEV)    - VORTICITY                         (INPUT)
!         PU(KPROMA,KFLEV)      - U COMPONENT OF THE WIND           (INPUT)
!         PV(KPROMA,KFLEV)      - V COMPONENT OF THE WIND           (INPUT)
!         PT(KPROMA,KFLEV)      - TEMPERATURE                       (INPUT)
!         PTM(KPROMA,KFLEV)     - N.S GRADIENT OF TEMPERATURE       (INPUT)
!         PTL(KPROMA,KFLEV)     - E.O GRADIENT OF TEMPERATURE       (INPUT)
!         PSP(KPROMA)           - SURFACE PRESSURE                  (INPUT)
!         PSPM(KPROMA)          - N.S GRADIENT OF SURFACE PRESSURE  (INPUT)
!         PSPL(KPROMA)          - E.O GRADIENT OF SURFACE PRESSURE  (INPUT)

!         PVO(KPROMA,KFLEV)     - POTENTIAL VORTICITY               (OUTPUT)
!         PTETA(KPROMA,KFLEV)   - POTENTIAL TEMPERATURE             (OUTPUT)

!        IMPLICIT ARGUMENTS :  CONSTANTS FROM YOMCST,PARDIM,YOMDIM,YOMGEM.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!       None.
!       Called by CPG.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        MATS HAMRUD AND PHILIPPE COURTIER  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 88-02-04
!        Modified by K. YESSAD (METEO-FRANCE CNRM/GMAP) 03/03/92.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RATM
USE YOMGEM   , ONLY : VBH


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


!     INPUT:
REAL_B :: PRESF(KPROMA,KFLEV)
REAL_B :: PRDELP(KPROMA,KFLEV)
REAL_B :: PKAP(KPROMA,KFLEV)
REAL_B :: PRCORI(KPROMA)
REAL_B :: PVOR(KPROMA,KFLEV)
REAL_B :: PU(KPROMA,KFLEV)
REAL_B :: PV(KPROMA,KFLEV)
REAL_B :: PT(KPROMA,KFLEV)
REAL_B :: PTM(KPROMA,KFLEV)
REAL_B :: PTL(KPROMA,KFLEV)
REAL_B :: PSP(KPROMA)
REAL_B :: PSPM(KPROMA)
REAL_B :: PSPL(KPROMA)
!     OUTPUT:
REAL_B :: PVO(KPROMA,KFLEV)
REAL_B :: PTETA(KPROMA,KFLEV)
!     LOCAL:
REAL_B :: ZTETAL(KPROMA,KFLEV),ZTETAM(KPROMA,KFLEV)
REAL_B :: ZPRESL(KPROMA,KFLEV),ZPRESM(KPROMA,KFLEV)
REAL_B :: ZUZ(KPROMA,KFLEV),ZVZ(KPROMA,KFLEV),ZTETAZ(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZGS2, ZGS2DP, ZGSDPB, ZGSDPT, ZKSPRES, ZUSPT, ZUSRATM, ZVBF


!     ------------------------------------------------------------------

!*       1.    COMPUTES PRESSURE W-E AND N-S DERIVATIVES.
!              ------------------------------------------

DO JLEV=1,KFLEV
  ZVBF=(VBH(JLEV-1)+VBH(JLEV))*_HALF_
  DO JROF=KSTART,KPROF
    ZPRESM(JROF,JLEV) = ZVBF*PSPM(JROF)
    ZPRESL(JROF,JLEV) = ZVBF*PSPL(JROF)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       2. COMPUTES POTENTIAL TEMPERATURE AND ITS W-E AND N-S DERIVATIVE.
!           --------------------------------------------------------------

ZUSRATM=_ONE_/RATM
DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    ZUSPT  = _ONE_/PT(JROF,JLEV)
    ZKSPRES= PKAP(JROF,JLEV)/PRESF(JROF,JLEV)
    PTETA(JROF,JLEV)=&
     &+PT(JROF,JLEV)*(PRESF(JROF,JLEV)*ZUSRATM)**(-PKAP(JROF,JLEV))
    ZTETAM(JROF,JLEV)=PTETA(JROF,JLEV)*&
     &(PTM(JROF,JLEV)*ZUSPT-ZKSPRES*ZPRESM(JROF,JLEV))
    ZTETAL(JROF,JLEV)=PTETA(JROF,JLEV)*&
     &(PTL(JROF,JLEV)*ZUSPT-ZKSPRES*ZPRESL(JROF,JLEV))
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*       3.    COMPUTES VERTICAL GRADIENTS.
!              ----------------------------

!     --- LEVELS 2 TO KFLEV-1 ----
ZGS2 = RG*_HALF_
DO JLEV=2,KFLEV-1
  DO JROF=KSTART,KPROF
    ZGS2DP=ZGS2*PRDELP(JROF,JLEV)
    ZUZ   (JROF,JLEV)=(PU   (JROF,JLEV+1)-PU   (JROF,JLEV-1))*ZGS2DP
    ZVZ   (JROF,JLEV)=(PV   (JROF,JLEV+1)-PV   (JROF,JLEV-1))*ZGS2DP
    ZTETAZ(JROF,JLEV)=(PTETA(JROF,JLEV+1)-PTETA(JROF,JLEV-1))*ZGS2DP
  ENDDO
ENDDO
!     --- LEVELS 1 AND KFLEV ----
DO JROF=KSTART,KPROF
  ZGSDPT=RG*PRDELP(JROF,1)
  ZUZ   (JROF,1)=(PU   (JROF,2)-PU   (JROF,1))*ZGSDPT
  ZVZ   (JROF,1)=(PV   (JROF,2)-PV   (JROF,1))*ZGSDPT
  ZTETAZ(JROF,1)=(PTETA(JROF,2)-PTETA(JROF,1))*ZGSDPT
  ZGSDPB=RG*PRDELP(JROF,KFLEV)
  ZUZ   (JROF,KFLEV)=(PU   (JROF,KFLEV)-PU   (JROF,KFLEV-1))*ZGSDPB
  ZVZ   (JROF,KFLEV)=(PV   (JROF,KFLEV)-PV   (JROF,KFLEV-1))*ZGSDPB
  ZTETAZ(JROF,KFLEV)=(PTETA(JROF,KFLEV)-PTETA(JROF,KFLEV-1))*ZGSDPB
ENDDO

!     ------------------------------------------------------------------

!*       4.    COMPUTES POTENTIAL VORTICITY.
!              -----------------------------

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF
    PVO(JROF,JLEV)=&
     &-(PVOR(JROF,JLEV)+PRCORI(JROF))*ZTETAZ(JROF,JLEV)&
     &+ZVZ(JROF,JLEV)*ZTETAL(JROF,JLEV)&
     &-ZUZ(JROF,JLEV)*ZTETAM(JROF,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPPVO
