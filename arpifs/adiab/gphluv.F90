SUBROUTINE GPHLUV(KPROMA,KSTART,KPROF &
                 &,PUT0,PVT0 &
                 &,PLHU0,PLHV0,PWW0 &
                 &,POROGL,POROGM &
                 &,POROGLL,POROGMM,POROGLM &
                 &,PVORT0,PDIVT0 &
                 &,PUT0L,PVT0L &
                 &,PALPH0,PTT0,PRRED0 )

!**** *GPHLUV* - wind components calculation in half-levels

!     Purpose.
!     --------
!           Compute wind components in half-levels
!           for non-hydrostatic dynamics

!**   Interface.
!     ----------
!        *CALL* *GPHLUV(

!        Explicit arguments :
!        --------------------


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        Interpolation from full-levels using logaritmic pressure profile
!        Then modify values on the top and bottom using boundary condition
!        (at the bottom free-slip condition)
!        Store also the weights of vertical interpolation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Radmila Bubnova & Martin Janousek,  CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : February 1996
!        10-11-97 : making more general module
!        Modified : JUNE  1998 by Danijel Cemas (Lower boundary 
!                   condition for pseudo vertical divergence)
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LVSLWBC
USE YOMCST   , ONLY : RG


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

REAL_B :: PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
REAL_B :: PLHU0 (KPROMA,0:NFLEVG), PLHV0 (KPROMA,0:NFLEVG)
REAL_B :: PWW0  (KPROMA,NFLEVG)
REAL_B :: POROGL(KPROMA)
REAL_B :: POROGM(KPROMA)
REAL_B :: POROGLL(KPROMA)
REAL_B :: POROGMM(KPROMA)
REAL_B :: POROGLM(KPROMA)
REAL_B :: PVORT0(KPROMA,NFLEVG)
REAL_B :: PDIVT0(KPROMA,NFLEVG)
REAL_B :: PUT0L(KPROMA,NFLEVG)
REAL_B :: PVT0L(KPROMA,NFLEVG)
REAL_B :: PALPH0(KPROMA,NFLEVG)
REAL_B :: PTT0(KPROMA,NFLEVG)
REAL_B :: PRRED0(KPROMA,NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: RALPD, RALPS, RALPW, RBETD, RBETS, RBETW,&
          &RCPV, RCS, RCW, RETV, RGAMD, RGAMS, RGAMW, &
          &RLSTT, RLVTT, RTT, RV, ZDELTU, ZDELTV, ZRG2, &
          &ZWL1U


#include "fcttrm.h"

!     ------------------------------------------------------------------

DO JROF=KSTART,KPROF
  DO JLEV=1, NFLEVG - 1

    ZWL1U=PWW0(JROF,JLEV)
    PLHU0(JROF,JLEV) = ZWL1U*PUT0(JROF,JLEV)+(_ONE_-ZWL1U)*PUT0(JROF,JLEV+1)
    PLHV0(JROF,JLEV) = ZWL1U*PVT0(JROF,JLEV)+(_ONE_-ZWL1U)*PVT0(JROF,JLEV+1)

  ENDDO
ENDDO

!     ------------------------------------------------------------------

DO JROF=KSTART,KPROF

!* Top half levels: wind

!* 3:

  PLHU0(JROF,3)=(_TWO_*PLHU0(JROF,3)+PLHU0(JROF,2))/3._JPRB
  PLHV0(JROF,3)=(_TWO_*PLHV0(JROF,3)+PLHV0(JROF,2))/3._JPRB

!* 2:

  PLHU0(JROF,2)=(_TWO_*PLHU0(JROF,1)+PLHU0(JROF,2))/3._JPRB
  PLHV0(JROF,2)=(_TWO_*PLHV0(JROF,1)+PLHV0(JROF,2))/3._JPRB
!* 1:

  PLHU0(JROF,1) = PUT0(JROF,1)
  PLHV0(JROF,1) = PVT0(JROF,1)

!* 0:

  PLHU0(JROF,0) = PUT0(JROF,1)
  PLHV0(JROF,0) = PVT0(JROF,1)

!* Bottom half levels: wind

  IF (LVSLWBC) THEN

    ZRG2=RG*RG
    ZDELTU = (PALPH0(JROF,NFLEVG)*PTT0(JROF,NFLEVG)&
     &*PRRED0(JROF,NFLEVG)&
     &/(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
     &* (2*POROGL(JROF)*PUT0L(JROF,NFLEVG)&
     &+POROGL(JROF)*(PDIVT0(JROF,NFLEVG)&
     &-PUT0L(JROF,NFLEVG))&
     &+POROGM(JROF)*(PVT0L(JROF,NFLEVG)&
     &-PVORT0(JROF,NFLEVG))&
     &+PUT0(JROF,NFLEVG)*POROGLL(JROF)&
     &+PVT0(JROF,NFLEVG)*POROGLM(JROF))
    ZDELTV = (PALPH0(JROF,NFLEVG)*PTT0(JROF,NFLEVG)&
     &*PRRED0(JROF,NFLEVG)&
     &/(ZRG2+POROGL(JROF)**2+POROGM(JROF)**2))&
     &* ( POROGM(JROF)*PUT0L(JROF,NFLEVG)+&
     &2*POROGM(JROF)*(PDIVT0(JROF,NFLEVG)&
     &-PUT0L(JROF,NFLEVG))&
     &+POROGL(JROF)*PVT0L(JROF,NFLEVG)&
     &+PUT0(JROF,NFLEVG)*POROGLM(JROF)&
     &+PVT0(JROF,NFLEVG)*POROGMM(JROF))

!* NFLEVG:
    PLHU0(JROF,NFLEVG) = PUT0(JROF,NFLEVG) - ZDELTU
    PLHV0(JROF,NFLEVG) = PVT0(JROF,NFLEVG) - ZDELTV

  ELSE

!* NFLEVG-3:

    PLHU0(JROF,NFLEVG-3)=(_TWO_*PLHU0(JROF,NFLEVG-3)+&
     &PLHU0(JROF,NFLEVG-2))/3._JPRB
    PLHV0(JROF,NFLEVG-3)=(_TWO_*PLHV0(JROF,NFLEVG-3)+&
     &PLHV0(JROF,NFLEVG-2))/3._JPRB

!* NFLEVG-2:

    PLHU0(JROF,NFLEVG-2)=(_TWO_*PLHU0(JROF,NFLEVG-1)+&
     &PLHU0(JROF,NFLEVG-2))/3._JPRB
    PLHV0(JROF,NFLEVG-2)=(_TWO_*PLHV0(JROF,NFLEVG-1)+&
     &PLHV0(JROF,NFLEVG-2))/3._JPRB

!* NFLEVG-1:

    PLHU0(JROF,NFLEVG-1) = PUT0(JROF,NFLEVG)
    PLHV0(JROF,NFLEVG-1) = PVT0(JROF,NFLEVG)

!* NFLEVG:

    PLHU0(JROF,NFLEVG) = PLHU0(JROF,NFLEVG-1)
    PLHV0(JROF,NFLEVG) = PLHV0(JROF,NFLEVG-1)

  ENDIF

ENDDO

RETURN
END SUBROUTINE GPHLUV
