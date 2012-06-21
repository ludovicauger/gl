      SUBROUTINE GPHLUV(KPROMA,KSTART,KPROF
     &                 ,PUT0,PVT0
     &                 ,PLHU0,PLHV0,PWW0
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
!        10-11-97 : making more general module
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
      REAL PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)

      REAL PLHU0 (KPROMA,0:NFLEVG), PLHV0 (KPROMA,0:NFLEVG)
      REAL PWW0  (KPROMA,NFLEVG)

#include "fcttrm.h"

!     ------------------------------------------------------------------

      DO JROF=KSTART,KPROF
        DO JLEV=1, NFLEVG - 1

          ZWL1U=PWW0(JROF,JLEV)                         
          PLHU0(JROF,JLEV) = ZWL1U*PUT0(JROF,JLEV)+(1.-ZWL1U)
     &                  *PUT0(JROF,JLEV+1)
          PLHV0(JROF,JLEV) = ZWL1U*PVT0(JROF,JLEV)+(1.-ZWL1U)
     &                  *PVT0(JROF,JLEV+1)

        ENDDO
      ENDDO

!     ------------------------------------------------------------------


      DO JROF=KSTART,KPROF

!* Top half levels: wind

!* 3:

        PLHU0(JROF,3)=(2.*PLHU0(JROF,3)+PLHU0(JROF,2))/3.
        PLHV0(JROF,3)=(2.*PLHV0(JROF,3)+PLHV0(JROF,2))/3.

!* 2:

        PLHU0(JROF,2)=(2.*PLHU0(JROF,1)+PLHU0(JROF,2))/3.
        PLHV0(JROF,2)=(2.*PLHV0(JROF,1)+PLHV0(JROF,2))/3.
!* 1:

        PLHU0(JROF,1) = PUT0(JROF,1)
        PLHV0(JROF,1) = PVT0(JROF,1)

!* 0:

        PLHU0(JROF,0) = PUT0(JROF,1)
        PLHV0(JROF,0) = PVT0(JROF,1)

!* Bottom half levels: wind

!* NFLEVG-3:

        PLHU0(JROF,NFLEVG-3)=(2.*PLHU0(JROF,NFLEVG-3)+
     &                        PLHU0(JROF,NFLEVG-2))/3.
        PLHV0(JROF,NFLEVG-3)=(2.*PLHV0(JROF,NFLEVG-3)+
     &                        PLHV0(JROF,NFLEVG-2))/3.

!* NFLEVG-2:

        PLHU0(JROF,NFLEVG-2)=(2.*PLHU0(JROF,NFLEVG-1)+
     &                        PLHU0(JROF,NFLEVG-2))/3.
        PLHV0(JROF,NFLEVG-2)=(2.*PLHV0(JROF,NFLEVG-1)+
     &                        PLHV0(JROF,NFLEVG-2))/3.

!* NFLEVG-1:

        PLHU0(JROF,NFLEVG-1) = PUT0(JROF,NFLEVG)
        PLHV0(JROF,NFLEVG-1) = PVT0(JROF,NFLEVG)

!* NFLEVG:

        PLHU0(JROF,NFLEVG) = PLHU0(JROF,NFLEVG-1)
        PLHV0(JROF,NFLEVG) = PLHV0(JROF,NFLEVG-1)


      ENDDO

      RETURN
      END SUBROUTINE GPHLUV
