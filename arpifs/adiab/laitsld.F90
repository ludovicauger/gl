SUBROUTINE LAITSLD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX &
                 &,PDLAT,PCLA,PDLO,KL0,PDVER,PVINTW &
                 &,PALFA,PXSL,POUT)

#ifdef DOC
!**** *LAITSLD  -  semi-LAgrangian scheme:
!                  Combination of a TRI-dimensional 32 points interpolation
!                  and a more diffusive interpolation in the SLHD scheme.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LAITSLD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,
!                      ,PDLAT,PCLA,PDLO,KL0,PDVER,PVINTW
!                      ,PALFA,PXSL,POUT)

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
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDVER   - weights for linear vertical interpolation
!          PVINTW  - weights for cubic vertical interpolation
!          PALFA   - function controlling mergence.
!          PXSL    - semi-lagrangian variable.

!        OUTPUT:
!          POUT    - interpolated variable, first by a 32 points interpolation,
!                    then corrected by diffusion.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINB.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD + F VANA
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : OCTOBER 2003.
!     ------------------------------------------------------------------
#endif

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
REAL_B,INTENT(IN)    :: PCLA(KPROMB,KFLEV,2:4)
REAL_B,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3)
INTEGER_M,INTENT(IN) :: KL0(KPROMB,KFLEV,0:3)
REAL_B,INTENT(IN)    :: PDVER(KPROMB,KFLEV)
REAL_B,INTENT(IN)    :: PVINTW(KPROMB,KFLEV,2:4)
REAL_B,INTENT(IN)    :: PALFA(KPROMB,KFLEV)
REAL_B,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1))

! * OUTPUT:
REAL_B,INTENT(OUT)   :: POUT (KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZOUTM(KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * First do a 32-points interpolation (result in POUT).
CALL LAITRI(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
 &,KFLDN,KFLDX &
 &,PDLAT,PCLA,PDLO,KL0,PDVER,PVINTW &
 &,PXSL,POUT)

! * Do then a "diffusive" trilinear interpolation (result in ZOUTM).
CALL LAITLI_HD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
 &,KFLDN,KFLDX &
 &,PDLAT,PDLO,KL0,PDVER &
 &,PXSL,ZOUTM)

! * Do a linear combination between the two interpolated quantities
!   (final result in POUT).
CALL LADIFF(KSTART,KPROF,KPROMB,KFLEV,PALFA,ZOUTM,POUT)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LAITSLD
