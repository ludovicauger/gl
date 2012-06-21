SUBROUTINE LAIDLIAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                   &,KFLDN,KFLDX &
                   &,PDLAT,PDLO,KL0 &
                   &,PXSL,PXF)

#ifdef DOC
!**** *LAIDLIAD-  semi-LAgrangian scheme:
!                 Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAIDLIAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                        ,KFLDN,KFLDX
!                        ,PDLAT,PDLO,KL0
!                        ,PXSL,PXF)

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

!        INPUT/OUTPUT:
!          PXSL    - semi-lagrangian variable.

!        INPUT:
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

! * DUMMY:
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
REAL_B,INTENT(INOUT) :: PXSL(KPROMA*(KFLDX-KFLDN+1))
REAL_B,INTENT(IN)    :: PXF(KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZDLAT, ZDLO1, ZDLO2, ZVALL01, ZVALL02


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


DO JROF=KSTART,KPROF
!DIR$ IVDEP
!OCL NOVREC
  DO JLEV=1,KFLEV

!     Computation of coordinates and distances.

    ZDLAT =PDLAT(JROF,JLEV)

    ZDLO1 =PDLO(JROF,JLEV,1)
    ZDLO2 =PDLO(JROF,JLEV,2)

!     Interpolation.

    ZVALL01=(_ONE_-ZDLAT)*PXF(JROF,JLEV)
    ZVALL02=ZDLAT*PXF(JROF,JLEV)
    PXSL(KL0(JROF,JLEV,1)+1)=PXSL(KL0(JROF,JLEV,1)+1)+(_ONE_-ZDLO1)*ZVALL01
    PXSL(KL0(JROF,JLEV,1)+2)=PXSL(KL0(JROF,JLEV,1)+2)+ZDLO1*ZVALL01
    PXSL(KL0(JROF,JLEV,2)+1)=PXSL(KL0(JROF,JLEV,2)+1)+(_ONE_-ZDLO2)*ZVALL02
    PXSL(KL0(JROF,JLEV,2)+2)=PXSL(KL0(JROF,JLEV,2)+2)+ZDLO2*ZVALL02

  ENDDO
ENDDO

RETURN
END SUBROUTINE LAIDLIAD




