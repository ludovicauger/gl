      SUBROUTINE GPHLUV(KPROMA,KSTART,KPROF
     &                 ,PUT0,PVT0,PUT9,PVT9
     &                 ,PLNPR,PALPH
     &                 ,PLHU0,PLHV0,PLHU9,PLHV9,PWW0
     &                 )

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
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEV
      USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,
     &            RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,
     &            RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,
     &            RALPD    ,RBETD    ,RGAMD


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
      REAL PUT0  (KPROMA,NFLEV), PVT0  (KPROMA,NFLEV)
      REAL PUT9  (KPROMA,NFLEV), PVT9  (KPROMA,NFLEV)
      REAL PLNPR (KPROMA,NFLEV), PALPH (KPROMA,NFLEV)

      REAL PLHU0 (KPROMA,0:NFLEV), PLHV0 (KPROMA,0:NFLEV)
      REAL PLHU9 (KPROMA,0:NFLEV), PLHV9 (KPROMA,0:NFLEV)
      REAL PWW0  (KPROMA,NFLEV)

#include "fcttrm.h"

!     ------------------------------------------------------------------

      DO JROF=KSTART,KPROF
        DO JLEV=2, NFLEV - 1

          ZWL1U=(PLNPR(JROF,JLEV+1)-PALPH(JROF,JLEV+1))
     &         /(PLNPR(JROF,JLEV+1)-PALPH(JROF,JLEV+1)+PALPH(JROF,JLEV))
          PWW0(JROF,JLEV) = ZWL1U
          PLHU0(JROF,JLEV) = ZWL1U*PUT0(JROF,JLEV)+(1.-ZWL1U)
     &                  *PUT0(JROF,JLEV+1)
          PLHV0(JROF,JLEV) = ZWL1U*PVT0(JROF,JLEV)+(1.-ZWL1U)
     &                  *PVT0(JROF,JLEV+1)
          PLHU9(JROF,JLEV)= ZWL1U*PUT9(JROF,JLEV)+(1.-ZWL1U)
     &                  *PUT9(JROF,JLEV+1)
          PLHV9(JROF,JLEV)= ZWL1U*PVT9(JROF,JLEV)+(1.-ZWL1U)
     &                  *PVT9(JROF,JLEV+1)

        ENDDO
      ENDDO

!     ------------------------------------------------------------------


      DO JROF=KSTART,KPROF

!* Top half levels: wind

        ZWL1U=(PLNPR(JROF,2)-PALPH(JROF,2))/(PLNPR(JROF,2)-PALPH(JROF,2)
     &      +PALPH(JROF,1))

        PWW0(JROF,1) = ZWL1U
        PLHU0(JROF,1) = ZWL1U*PUT0(JROF,1)+(1.-ZWL1U)*PUT0(JROF,2)
        PLHV0(JROF,1) = ZWL1U*PVT0(JROF,1)+(1.-ZWL1U)*PVT0(JROF,2)
        PLHU9(JROF,1) = ZWL1U*PUT9(JROF,1)+(1.-ZWL1U)*PUT9(JROF,2)
        PLHV9(JROF,1) = ZWL1U*PVT9(JROF,1)+(1.-ZWL1U)*PVT9(JROF,2)

!* 3:

        PLHU0(JROF,3)=(2.*PLHU0(JROF,3)+PLHU0(JROF,2))/3.
        PLHV0(JROF,3)=(2.*PLHV0(JROF,3)+PLHV0(JROF,2))/3.
        PLHU9(JROF,3)=(2.*PLHU9(JROF,3)+
     &                        PLHU9(JROF,2))/3.
        PLHV9(JROF,3)=(2.*PLHV9(JROF,3)+
     &                        PLHV9(JROF,2))/3.

!* 2:

        PLHU0(JROF,2)=(2.*PLHU0(JROF,1)+PLHU0(JROF,2))/3.
        PLHV0(JROF,2)=(2.*PLHV0(JROF,1)+PLHV0(JROF,2))/3.
        PLHU9(JROF,2)=(2.*PLHU9(JROF,1)+
     &                        PLHU9(JROF,2))/3.
        PLHV9(JROF,2)=(2.*PLHV9(JROF,1)+
     &                        PLHV9(JROF,2))/3.

!* 1:

        PLHU0(JROF,1) = PUT0(JROF,1)
        PLHV0(JROF,1) = PVT0(JROF,1)
        PLHU9(JROF,1) = PUT9(JROF,1)
        PLHV9(JROF,1) = PVT9(JROF,1)

!* 0:

        PLHU0(JROF,0) = PUT0(JROF,1)
        PLHV0(JROF,0) = PVT0(JROF,1)
        PLHU9(JROF,0) = PUT9(JROF,1)
        PLHV9(JROF,0) = PVT9(JROF,1)

!* Bottom half levels: wind

        PWW0(JROF,NFLEV) = 0.

!* NFLEV-3:

        PLHU0(JROF,NFLEV-3)=(2.*PLHU0(JROF,NFLEV-3)+
     &                        PLHU0(JROF,NFLEV-2))/3.
        PLHV0(JROF,NFLEV-3)=(2.*PLHV0(JROF,NFLEV-3)+
     &                        PLHV0(JROF,NFLEV-2))/3.
        PLHU9(JROF,NFLEV-3)=(2.*PLHU9(JROF,NFLEV-3)+
     &                        PLHU9(JROF,NFLEV-2))/3.
        PLHV9(JROF,NFLEV-3)=(2.*PLHV9(JROF,NFLEV-3)+
     &                        PLHV9(JROF,NFLEV-2))/3.

!* NFLEV-2:

        PLHU0(JROF,NFLEV-2)=(2.*PLHU0(JROF,NFLEV-1)+
     &                        PLHU0(JROF,NFLEV-2))/3.
        PLHV0(JROF,NFLEV-2)=(2.*PLHV0(JROF,NFLEV-1)+
     &                        PLHV0(JROF,NFLEV-2))/3.
        PLHU9(JROF,NFLEV-2)=(2.*PLHU9(JROF,NFLEV-1)+
     &                        PLHU9(JROF,NFLEV-2))/3.
        PLHV9(JROF,NFLEV-2)=(2.*PLHV9(JROF,NFLEV-1)+
     &                        PLHV9(JROF,NFLEV-2))/3.

!* NFLEV-1:

        PLHU0(JROF,NFLEV-1) = PUT0(JROF,NFLEV)
        PLHV0(JROF,NFLEV-1) = PVT0(JROF,NFLEV)
        PLHU9(JROF,NFLEV-1) = PUT9(JROF,NFLEV)
        PLHV9(JROF,NFLEV-1) = PVT9(JROF,NFLEV)

!* NFLEV:

        PLHU0(JROF,NFLEV) = PLHU0(JROF,NFLEV-1)
        PLHV0(JROF,NFLEV) = PLHV0(JROF,NFLEV-1)
        PLHU9(JROF,NFLEV) = PLHU9(JROF,NFLEV-1)
        PLHV9(JROF,NFLEV) = PLHV9(JROF,NFLEV-1)


      ENDDO

      RETURN
      END SUBROUTINE GPHLUV
