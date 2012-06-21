SUBROUTINE LAIDLI(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX &
                 &,PDLAT,PDLO,KL0 &
                 &,PXSL,PXF)

#ifdef DOC
!**** *LAIDLI  -  semi-LAgrangian scheme:
!                 Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAIDLI(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX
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

! * INPUT:
INTEGER_M,INTENT(IN) :: KPROMA
INTEGER_M,INTENT(IN) :: KPROMB
INTEGER_M,INTENT(IN) :: KSTART
INTEGER_M,INTENT(IN) :: KPROF
INTEGER_M,INTENT(IN) :: KFLEV
INTEGER_M,INTENT(IN) :: KFLDN
INTEGER_M,INTENT(IN) :: KFLDX
REAL_B,INTENT(IN)    :: PDLAT(KPROMB,KFLEV)
REAL_B,INTENT(IN)    :: PDLO(KPROMB,KFLEV,1:2)
INTEGER_M,INTENT(IN) :: KL0(KPROMB,KFLEV,1:2)
REAL_B,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1))

! * OUTPUT:
REAL_B,INTENT(OUT)   :: PXF (KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZDLAT, ZDLO1, ZDLO2, ZVALLO1, ZVALLO2


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

!     Computation of coordinates and distances.

    ZDLAT =PDLAT(JROF,JLEV)

    ZDLO1 =PDLO(JROF,JLEV,1)
    ZDLO2 =PDLO(JROF,JLEV,2)

!     Interpolation.

    ZVALLO1=PXSL(KL0(JROF,JLEV,1)+1) + ZDLO1*&
     &( PXSL(KL0(JROF,JLEV,1)+2)-PXSL(KL0(JROF,JLEV,1)+1) )
    ZVALLO2=PXSL(KL0(JROF,JLEV,2)+1) + ZDLO2*&
     &( PXSL(KL0(JROF,JLEV,2)+2)-PXSL(KL0(JROF,JLEV,2)+1) )
    PXF(JROF,JLEV)= ZVALLO1 + ZDLAT*(ZVALLO2-ZVALLO1)

  ENDDO
ENDDO

RETURN
END SUBROUTINE LAIDLI



