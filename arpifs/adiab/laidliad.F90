SUBROUTINE LAIDLIAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                   &,KFLDN,KFLDX,KBUF &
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
!                        ,KFLDN,KFLDX,KBUF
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

REAL_B :: PDLAT(KPROMB,KFLEV)
REAL_B :: PDLO (KPROMB,KFLEV,1:2)
INTEGER_M :: KL0(KPROMB,KFLEV,1:2)
REAL_B :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
REAL_B :: PXF (KPROMB,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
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




