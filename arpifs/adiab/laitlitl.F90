SUBROUTINE LAITLITL(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                   &,KFLDN,KFLDX &
                   &,PDLAT,PDLO,KL0,PDVER,PDLAT5,PDLO5,PDVER5 &
                   &,PXSL,PXSL5,PXF,PXF5)

#ifdef DOC
!**** *LAITLITL - semi-LAgrangian scheme: (tangent-linear version)
!                 Trilinear interpolations for one variable.

!     Purpose.
!     --------
!       Performs trilinear interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAITLITL(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX
!                      ,PDLAT,PDLO,KL0,PDVER,PDLAT5,PDLO5,PDVER5
!                      ,PXSL,PXSL5,PXF,PXF5)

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
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PXSL    - semi-lagrangian variable.
! ------------------------trajectory variables --------------------------
!          PDLAT5  - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          PDVER5  - weights (distances) for vertical linear interpolation
!                    on a same vertical.
!          PXSL5   - semi-lagrangian variable.
! -----------------------------------------------------------------------

!        OUTPUT:
!          PXF     - interpolated variable.
!          PXF5    - interpolated variable (TRAJECTORY).

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINTL.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)                   

!     Modifications.
!     --------------
!        Original : 99/07/06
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
REAL_B,INTENT(IN)    :: PDVER(KPROMB,KFLEV)
REAL_B,INTENT(IN)    :: PDLAT5(KPROMB,KFLEV)
REAL_B,INTENT(IN)    :: PDLO5(KPROMB,KFLEV,1:2)
REAL_B,INTENT(IN)    :: PDVER5(KPROMB,KFLEV)
REAL_B,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1))
REAL_B,INTENT(IN)    :: PXSL5(KPROMA*(KFLDX-KFLDN+1))

! * OUTPUT:
REAL_B,INTENT(OUT)   :: PXF (KPROMB,KFLEV)
REAL_B,INTENT(OUT)   :: PXF5(KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IV1L1, IV1L2, IV2L1, IV2L2, JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZDLAT, ZDLO1, ZDLO2, ZDVER, ZINF, ZINFLO1,&
          &ZINFLO2, ZSUP, ZSUPLO1, ZSUPLO2,&
          &ZDLAT5, ZDLO15, ZDLO25, ZDVER5, ZINF5, ZINFLO15,&
          &ZINFLO25, ZSUP5, ZSUPLO15, ZSUPLO25


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


IV1L1=1+KPROMA
IV1L2=2+KPROMA
IV2L1=IV1L1+KPROMA
IV2L2=IV1L2+KPROMA

DO JLEV=1,KFLEV
  DO JROF=KSTART,KPROF

!     Computation of coordinates and distances.

    ZDLAT5=PDLAT5(JROF,JLEV)
    ZDLAT =PDLAT(JROF,JLEV)

    ZDLO15=PDLO5(JROF,JLEV,1)
    ZDLO1 =PDLO(JROF,JLEV,1)
    ZDLO25=PDLO5(JROF,JLEV,2)
    ZDLO2 =PDLO(JROF,JLEV,2)

    ZDVER5=PDVER5(JROF,JLEV)
    ZDVER =PDVER(JROF,JLEV)

!     Interpolation.

    ZSUPLO15=PXSL5(KL0(JROF,JLEV,1)+IV1L1) + ZDLO15*&
     &( PXSL5(KL0(JROF,JLEV,1)+IV1L2)-PXSL5(KL0(JROF,JLEV,1)+IV1L1) )
    ZSUPLO1=PXSL(KL0(JROF,JLEV,1)+IV1L1) + ZDLO15*&
     &( PXSL(KL0(JROF,JLEV,1)+IV1L2)-PXSL(KL0(JROF,JLEV,1)+IV1L1) )&
     &+ZDLO1*&
     &( PXSL5(KL0(JROF,JLEV,1)+IV1L2)-PXSL5(KL0(JROF,JLEV,1)+IV1L1) )
    ZSUPLO25=PXSL5(KL0(JROF,JLEV,2)+IV1L1) + ZDLO25*&
     &( PXSL5(KL0(JROF,JLEV,2)+IV1L2)-PXSL5(KL0(JROF,JLEV,2)+IV1L1) )
    ZSUPLO2=PXSL(KL0(JROF,JLEV,2)+IV1L1) + ZDLO25*&
     &( PXSL(KL0(JROF,JLEV,2)+IV1L2)-PXSL(KL0(JROF,JLEV,2)+IV1L1) )&
     &+ZDLO2*&
     &( PXSL5(KL0(JROF,JLEV,2)+IV1L2)-PXSL5(KL0(JROF,JLEV,2)+IV1L1) )
    ZSUP5  =  ZSUPLO15+ ZDLAT5*(ZSUPLO25-ZSUPLO15)
    ZSUP   =  ZSUPLO1 + ZDLAT5*(ZSUPLO2-ZSUPLO1) &
     &                + ZDLAT*(ZSUPLO25-ZSUPLO15)

    ZINFLO15=PXSL5(KL0(JROF,JLEV,1)+IV2L1) + ZDLO15*&
     &( PXSL5(KL0(JROF,JLEV,1)+IV2L2)-PXSL5(KL0(JROF,JLEV,1)+IV2L1) )
    ZINFLO1=PXSL(KL0(JROF,JLEV,1)+IV2L1) + ZDLO15*&
     &( PXSL(KL0(JROF,JLEV,1)+IV2L2)-PXSL(KL0(JROF,JLEV,1)+IV2L1) )&
     &+ZDLO1*&
     &( PXSL5(KL0(JROF,JLEV,1)+IV2L2)-PXSL5(KL0(JROF,JLEV,1)+IV2L1) )
    ZINFLO25=PXSL5(KL0(JROF,JLEV,2)+IV2L1) + ZDLO25*&
     &( PXSL5(KL0(JROF,JLEV,2)+IV2L2)-PXSL5(KL0(JROF,JLEV,2)+IV2L1) )
    ZINFLO2=PXSL(KL0(JROF,JLEV,2)+IV2L1) + ZDLO25*&
     &( PXSL(KL0(JROF,JLEV,2)+IV2L2)-PXSL(KL0(JROF,JLEV,2)+IV2L1) )&
     &+ZDLO2*&
     &( PXSL5(KL0(JROF,JLEV,2)+IV2L2)-PXSL5(KL0(JROF,JLEV,2)+IV2L1) )
    ZINF5  =  ZINFLO15+ ZDLAT5*(ZINFLO25-ZINFLO15)
    ZINF   =  ZINFLO1 + ZDLAT5*(ZINFLO2-ZINFLO1) &
     &                + ZDLAT*(ZINFLO25-ZINFLO15)

    PXF5(JROF,JLEV)= ZSUP5 + ZDVER5*(ZINF5-ZSUP5)
    PXF(JROF,JLEV)= ZSUP + ZDVER5*(ZINF-ZSUP) +ZDVER*(ZINF5-ZSUP5)

  ENDDO
ENDDO

RETURN
END SUBROUTINE LAITLITL



