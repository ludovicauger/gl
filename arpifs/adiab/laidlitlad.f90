SUBROUTINE LAIDLITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX,KBUF &
                 &,PDLAT,PDLO,PDLAT5,PDLO5,KL0 &
                 &,PXSL,PXSL5,PXF,PXF5)

#ifdef DOC
!**** *LAIDLITLAD - semi-LAgrangian scheme:   (adjoint version)
!                 Bilinear horizontal interpolations for one variable.
!     N.B.: Not to be confused with LAIDLIAD, which is used when the
!     interpolation point is NOT a function of the control variable!

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAIDLITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KBUF
!                      ,PDLAT,PDLO,KL0,PXSL
!                      ,PDLAT5,PDLO5,KL0,PXSL5
!                      ,PXF,PXF5)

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
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXF     - interpolated variable.
! ----------------------- trajectory variables ---------------------------
!          PDLAT5  - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          PXSL5   - semi-lagrangian variable.
! ------------------------------------------------------------------------

!        OUTPUT:
!          PXF5    - interpolated variable (TRAJECTORY).

!        INPUT/OUTPUT:
!          PDLAT   - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          PXSL    - semi-lagrangian variable.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD, LARCIN2AD

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)

!     Modifications.
!     --------------
!        Original : 98/10/15.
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

INTEGER_M :: KL0(KPROMB,KFLEV,1:2)
REAL_B :: PDLAT5(KPROMB,KFLEV)
REAL_B :: PDLO5 (KPROMB,KFLEV,1:2)
REAL_B :: PXSL5(KPROMA*(KFLDX-KFLDN+1)*KBUF)
REAL_B :: PXF (KPROMB,KFLEV)
!     OUTPUT:
REAL_B :: PXF5(KPROMB,KFLEV)
!     INPUT/OUTPUT:
REAL_B :: PDLAT(KPROMB,KFLEV)
REAL_B :: PDLO (KPROMB,KFLEV,1:2)
REAL_B :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDLAT, ZDLAT5, ZDLO1, ZDLO15, ZDLO2, ZDLO25,&
          &ZVALLO1, ZVALLO15, ZVALLO2, ZVALLO25


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


DO JLEV=1,KFLEV
!OCL NOVREC
  DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

    ZDLAT5 =PDLAT5(JROF,JLEV)
    ZDLO15 =PDLO5(JROF,JLEV,1)
    ZDLO25 =PDLO5(JROF,JLEV,2)

!     Interpolation (TRAJECTORY).

    ZVALLO15=PXSL5(KL0(JROF,JLEV,1)+1) + ZDLO15*&
     &( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
    ZVALLO25=PXSL5(KL0(JROF,JLEV,2)+1) + ZDLO25*&
     &( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )
!         May not need this, but keep it for now:
    PXF5(JROF,JLEV)= ZVALLO15 + ZDLAT5*(ZVALLO25-ZVALLO15)

!     Interpolation (adjoint).

    ZVALLO1=(_ONE_-ZDLAT5)*PXF(JROF,JLEV)
    ZVALLO2=ZDLAT5*PXF(JROF,JLEV)
    ZDLAT=(ZVALLO25-ZVALLO15)*PXF(JROF,JLEV)
    PXSL(KL0(JROF,JLEV,1)+1)=PXSL(KL0(JROF,JLEV,1)+1)+(_ONE_-ZDLO15)*ZVALLO1
    PXSL(KL0(JROF,JLEV,1)+2)=PXSL(KL0(JROF,JLEV,1)+2)+ZDLO15*ZVALLO1
    ZDLO1=ZVALLO1*( PXSL5(KL0(JROF,JLEV,1)+2)-PXSL5(KL0(JROF,JLEV,1)+1) )
    PXSL(KL0(JROF,JLEV,2)+1)=PXSL(KL0(JROF,JLEV,2)+1)+(_ONE_-ZDLO25)*ZVALLO2
    PXSL(KL0(JROF,JLEV,2)+2)=PXSL(KL0(JROF,JLEV,2)+2)+ZDLO25*ZVALLO2
    ZDLO2=ZVALLO2*( PXSL5(KL0(JROF,JLEV,2)+2)-PXSL5(KL0(JROF,JLEV,2)+1) )

    PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)+ZDLAT
    PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
    PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2

  ENDDO
ENDDO

RETURN
END SUBROUTINE LAIDLITLAD



