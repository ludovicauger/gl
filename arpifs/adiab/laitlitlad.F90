SUBROUTINE LAITLITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                   &,KFLDN,KFLDX,KBUF,KBASE &
                   &,PDLAT,PDLO,KL0,PDVER,PDLAT5,PDLO5,PDVER5 &
                   &,KINC,PZINC,PXSL5,PXF,PXF5)

#ifdef DOC
!**** *LAITLITLAD - semi-LAgrangian scheme: (adjoint version)
!                 Trilinear interpolations for one variable.

!     Purpose.
!     --------
!       Performs trilinear interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAITLITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KBUF,KBASE
!                      ,PDLAT,PDLO,PDLAT5,PDLO5,KL0,PDVER,PDVER5
!                      ,KINC,PZINC,PXSL5,PXF,PXF5)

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
!          KBASE   - base address for increments.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXF     - interpolated variable.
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
!          KINC    - addresses for increments.
!          PZINC   - increments (saved for later).
!          PXF5    - interpolated variable (TRAJECTORY).

!        INPUT/OUTPUT:
!          PDLAT   - weight (distance) for horizontal linear interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal linear interpolation
!                    on a same longitude.
!          PDVER   - weights (distances) for vertical linear interpolation
!                    on a same vertical.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        C. Temperton (ECMWF)                   

!     Modifications.
!     --------------
!        Original : 99/09/22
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
INTEGER_M :: KBASE

INTEGER_M :: KL0(KPROMB,KFLEV,1:2)
REAL_B :: PDLAT5(KPROMB,KFLEV)
REAL_B :: PDLO5 (KPROMB,KFLEV,1:2)
REAL_B :: PDVER5(KPROMB,KFLEV)
REAL_B :: PXSL5(KPROMA*(KFLDX-KFLDN+1)*KBUF)
REAL_B :: PXF (KPROMB,KFLEV)
!     OUTPUT:
INTEGER_M :: KINC(KPROMB,KFLEV,8)
REAL_B :: PZINC(KPROMB,KFLEV,8)
REAL_B :: PXF5(KPROMB,KFLEV)
!     INPUT/OUTPUT:
REAL_B :: PDLAT(KPROMB,KFLEV)
REAL_B :: PDLO (KPROMB,KFLEV,1:2)
REAL_B :: PDVER(KPROMB,KFLEV)
REAL_B :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IV1L1, IV1L2, IV2L1, IV2L2, JLEV, JROF

!     LOCAL REAL SCALARS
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

!OCL NOVREC
  DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

    ZDLAT5=PDLAT5(JROF,JLEV)
    ZDLO15=PDLO5(JROF,JLEV,1)
    ZDLO25=PDLO5(JROF,JLEV,2)
    ZDVER5=PDVER5(JROF,JLEV)

!     Interpolation (TRAJECTORY).

    ZSUPLO15=PXSL5(KL0(JROF,JLEV,1)+IV1L1) + ZDLO15*&
     &( PXSL5(KL0(JROF,JLEV,1)+IV1L2)-PXSL5(KL0(JROF,JLEV,1)+IV1L1) )
    ZSUPLO25=PXSL5(KL0(JROF,JLEV,2)+IV1L1) + ZDLO25*&
     &( PXSL5(KL0(JROF,JLEV,2)+IV1L2)-PXSL5(KL0(JROF,JLEV,2)+IV1L1) )
    ZSUP5  =  ZSUPLO15+ ZDLAT5*(ZSUPLO25-ZSUPLO15)

    ZINFLO15=PXSL5(KL0(JROF,JLEV,1)+IV2L1) + ZDLO15*&
     &( PXSL5(KL0(JROF,JLEV,1)+IV2L2)-PXSL5(KL0(JROF,JLEV,1)+IV2L1) )
    ZINFLO25=PXSL5(KL0(JROF,JLEV,2)+IV2L1) + ZDLO25*&
     &( PXSL5(KL0(JROF,JLEV,2)+IV2L2)-PXSL5(KL0(JROF,JLEV,2)+IV2L1) )
    ZINF5  =  ZINFLO15+ ZDLAT5*(ZINFLO25-ZINFLO15)

    PXF5(JROF,JLEV)= ZSUP5 + ZDVER5*(ZINF5-ZSUP5)

!     Interpolation (adjoint).

    KINC(JROF,JLEV,1)=KBASE+KL0(JROF,JLEV,1)+IV1L1
    KINC(JROF,JLEV,2)=KBASE+KL0(JROF,JLEV,1)+IV1L2
    KINC(JROF,JLEV,3)=KBASE+KL0(JROF,JLEV,1)+IV2L1
    KINC(JROF,JLEV,4)=KBASE+KL0(JROF,JLEV,1)+IV2L2
    KINC(JROF,JLEV,5)=KBASE+KL0(JROF,JLEV,2)+IV1L1
    KINC(JROF,JLEV,6)=KBASE+KL0(JROF,JLEV,2)+IV1L2
    KINC(JROF,JLEV,7)=KBASE+KL0(JROF,JLEV,2)+IV2L1
    KINC(JROF,JLEV,8)=KBASE+KL0(JROF,JLEV,2)+IV2L2

    ZSUP=(_ONE_-ZDVER5)* PXF(JROF,JLEV)
    ZINF=ZDVER5*PXF(JROF,JLEV)
    ZDVER=(ZINF5-ZSUP5)*PXF(JROF,JLEV)

    ZINFLO1=(_ONE_-ZDLAT5)*ZINF
    ZINFLO2=ZDLAT5*ZINF
    ZDLAT=(ZINFLO25-ZINFLO15)*ZINF

    PZINC(JROF,JLEV,3)=(_ONE_-ZDLO15)*ZINFLO1
    PZINC(JROF,JLEV,4)=ZDLO15*ZINFLO1
    ZDLO1=(PXSL5(KL0(JROF,JLEV,1)+IV2L2)-PXSL5(KL0(JROF,JLEV,1)+IV2L1))&
     &*ZINFLO1
    PZINC(JROF,JLEV,7)=(_ONE_-ZDLO25)*ZINFLO2
    PZINC(JROF,JLEV,8)=ZDLO25*ZINFLO2
    ZDLO2=(PXSL5(KL0(JROF,JLEV,2)+IV2L2)-PXSL5(KL0(JROF,JLEV,2)+IV2L1))&
     &*ZINFLO2

    ZSUPLO1=(_ONE_-ZDLAT5)*ZSUP
    ZSUPLO2=ZDLAT5*ZSUP
    ZDLAT=ZDLAT+(ZSUPLO25-ZSUPLO15)*ZSUP

    PZINC(JROF,JLEV,1)=(_ONE_-ZDLO15)*ZSUPLO1
    PZINC(JROF,JLEV,2)=ZDLO15*ZSUPLO1
    ZDLO1=ZDLO1 + &
     &(PXSL5(KL0(JROF,JLEV,1)+IV1L2)-PXSL5(KL0(JROF,JLEV,1)+IV1L1))&
     &*ZSUPLO1
    PZINC(JROF,JLEV,5)=(_ONE_-ZDLO25)*ZSUPLO2
    PZINC(JROF,JLEV,6)=ZDLO25*ZSUPLO2
    ZDLO2=ZDLO2 + &
     &(PXSL5(KL0(JROF,JLEV,2)+IV1L2)-PXSL5(KL0(JROF,JLEV,2)+IV1L1))&
     &*ZSUPLO2

    PDLAT(JROF,JLEV)=PDLAT(JROF,JLEV)+ZDLAT
    PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
    PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
    PDVER(JROF,JLEV)=PDVER(JROF,JLEV)+ZDVER

  ENDDO
ENDDO

RETURN
END SUBROUTINE LAITLITLAD



