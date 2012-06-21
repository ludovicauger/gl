SUBROUTINE LAIDLIOBS(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX,KBUF &
                 &,PDLAT,PDLO,KL0 &
                 &,PXSL,PXF)

#ifdef DOC
!**** *LAIDLIOBS  -  semi-LAgrangian scheme:
!                 Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAIDLIOBS(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KBUF
!                      ,PDLAT,PDLO,KL0
!                      ,PXSL,PXF)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KFLDN   - number of the first field.
!          KFLDX   - number of the last field.
!          KBUF    - number of buffers.
!          PDLAT   - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXSL    - semi-lagrangian variable.

!        OUTPUT:
!          PXF     - interpolated variable.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCIN.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD, after the subroutines LAGINL3
!        written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!     ------------------------------------------------------------------
#endif
!     INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBUF
INTEGER_M :: KFLDN
INTEGER_M :: KFLDX
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KPROMB
INTEGER_M :: KSTART

REAL_B :: PDLAT(KPROMB)
REAL_B :: PDLO (KPROMB,1:2)
INTEGER_M :: KL0(KPROMB,2,2)
REAL_B :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
REAL_B :: PXF (KPROMB,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IP11, IP12, IP21, IP22, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDLAT, ZDLO1, ZDLO2, ZVALLO1, ZVALLO2


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

!     Computation of coordinates and distances.

    ZDLAT =PDLAT(JROF)

    ZDLO1 =PDLO(JROF,1)
    ZDLO2 =PDLO(JROF,2)

    IP11 = KL0(JROF,1,1)+(JLEV-1)*KPROMA
    IP12 = KL0(JROF,1,2)+(JLEV-1)*KPROMA
    IP21 = KL0(JROF,2,1)+(JLEV-1)*KPROMA
    IP22 = KL0(JROF,2,2)+(JLEV-1)*KPROMA

!     Interpolation.

    ZVALLO1=PXSL(IP11) + ZDLO1*( PXSL(IP12)-PXSL(IP11) )
    ZVALLO2=PXSL(IP21) + ZDLO2*( PXSL(IP22)-PXSL(IP21) )
    PXF(JROF,JLEV)= ZVALLO1 + ZDLAT*(ZVALLO2-ZVALLO1)

  ENDDO
ENDDO

RETURN
END SUBROUTINE LAIDLIOBS
