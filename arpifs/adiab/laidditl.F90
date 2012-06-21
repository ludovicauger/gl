SUBROUTINE LAIDDITL(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX,KBUF &
                 &,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,KL0 &
                 &,PXSL,PXSL5,PXF,PXF5)

#ifdef DOC
!**** *LAIDDITL - semi-LAgrangian scheme:    (tangent-linear version)
!                 BI-dimensional 12 points interpolations.

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDITL(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KBUF
!                      ,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,KL0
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
!          KBUF    - number of buffers.
!          PDLAT   - latitudinal distance
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
! ----------------------- trajectory variables ----------------------------
!          PDLAT5  - latitudinal distance
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
! -------------------------------------------------------------------------
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXSL    - semi-lagrangian variable.
!          PXSL5   - semi-lagrangian variable.   (trajectory)

!        OUTPUT:
!          PXF     - interpolated variable.
!          PXF5    - interpolated variable.    (trajectory)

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
!        Original : 98/06/13.

!     ------------------------------------------------------------------
#endif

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



!     INPUT:
REAL_B :: PDLAT (KPROMB,KFLEV)
REAL_B :: PCLA (KPROMB,KFLEV,2:4)
REAL_B :: PDLO (KPROMB,KFLEV,0:3)
REAL_B :: PDLAT5 (KPROMB,KFLEV)
REAL_B :: PCLA5 (KPROMB,KFLEV,2:4)
REAL_B :: PDLO5 (KPROMB,KFLEV,0:3)
INTEGER_M :: KL0(KPROMB,KFLEV,0:3)
REAL_B :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
REAL_B :: PXSL5(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
REAL_B :: PXF (KPROMB,KFLEV)
REAL_B :: PXF5 (KPROMB,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: PD, Z11, Z115, Z12, Z125, Z21, Z215, Z22,&
          &Z225, ZCLA2, ZCLA25, ZCLA3, ZCLA35, ZCLA4, &
          &ZCLA45, ZDLAT, ZDLAT5, ZDLO, ZDLO1, ZDLO15, &
          &ZDLO2, ZDLO25, ZDLO3, ZDLO35, ZDLO5, ZVALLO, &
          &ZVALLO1, ZVALLO15, ZVALLO2, ZVALLO25, ZVALLO3, &
          &ZVALLO35, ZVALLO5

!     LOCAL REAL FUNCTIONS
REAL_B :: FCLO1
REAL_B :: FCLO2
REAL_B :: FCLO3
REAL_B :: FCLO4
REAL_B :: FDCLO1
REAL_B :: FDCLO2
REAL_B :: FDCLO3
REAL_B :: FDCLO4


!     FUNCTIONS:
FCLO1(PD)=-PD*(PD-_ONE_)*(PD-_TWO_)/6._JPRB
FCLO2(PD)= _HALF_*(PD+_ONE_)*(PD-_TWO_)*(PD-_ONE_)
FCLO3(PD)=-_HALF_*(PD+_ONE_)*(PD-_TWO_)* PD
FCLO4(PD)=PD*(PD-_ONE_)*(PD+_ONE_)/6._JPRB
FDCLO1(PD)=-(3._JPRB*PD*(PD-_TWO_)+_TWO_)/6._JPRB
FDCLO2(PD)= _HALF_*(3._JPRB*PD*PD-4._JPRB*PD-_ONE_)
FDCLO3(PD)=-_HALF_*(3._JPRB*PD*PD-_TWO_*PD-_TWO_)
FDCLO4(PD)=(3._JPRB*PD*PD-_ONE_)/6._JPRB

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


DO JLEV=1,KFLEV

  DO JROF=KSTART,KPROF

    ZDLAT5 =PDLAT5(JROF,JLEV)
    ZCLA25 =PCLA5(JROF,JLEV,2)
    ZCLA35 =PCLA5(JROF,JLEV,3)
    ZCLA45 =PCLA5(JROF,JLEV,4)

    ZDLAT =PDLAT(JROF,JLEV)
    ZCLA2 =PCLA(JROF,JLEV,2)
    ZCLA3 =PCLA(JROF,JLEV,3)
    ZCLA4 =PCLA(JROF,JLEV,4)

    ZDLO5  =PDLO5(JROF,JLEV,0)
    ZDLO15 =PDLO5(JROF,JLEV,1)
    ZDLO25 =PDLO5(JROF,JLEV,2)
    ZDLO35 =PDLO5(JROF,JLEV,3)

    ZDLO  =PDLO(JROF,JLEV,0)
    ZDLO1 =PDLO(JROF,JLEV,1)
    ZDLO2 =PDLO(JROF,JLEV,2)
    ZDLO3 =PDLO(JROF,JLEV,3)

    Z115=PXSL5(KL0(JROF,JLEV,1)+1)
    Z215=PXSL5(KL0(JROF,JLEV,1)+2)
    Z125=PXSL5(KL0(JROF,JLEV,2)+1)
    Z225=PXSL5(KL0(JROF,JLEV,2)+2)

    Z11=PXSL(KL0(JROF,JLEV,1)+1)
    Z21=PXSL(KL0(JROF,JLEV,1)+2)
    Z12=PXSL(KL0(JROF,JLEV,2)+1)
    Z22=PXSL(KL0(JROF,JLEV,2)+2)

!        interpolation.

    ZVALLO5 =PXSL5(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
     &( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )
    ZVALLO =PXSL(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
     &( PXSL(KL0(JROF,JLEV,0)+2)-PXSL(KL0(JROF,JLEV,0)+1) )&
     &+ ZDLO *&
     &( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )
    ZVALLO15=PXSL5(KL0(JROF,JLEV,1)  )&
     &+FCLO2(ZDLO15)*&
     &( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
     &+FCLO3(ZDLO15)*&
     &( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
     &+FCLO4(ZDLO15)*&
     &( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )
    ZVALLO1=PXSL(KL0(JROF,JLEV,1)  )&
     &+FCLO2(ZDLO15)*&
     &( Z11-PXSL(KL0(JROF,JLEV,1)  ) )&
     &+FCLO3(ZDLO15)*&
     &( Z21-PXSL(KL0(JROF,JLEV,1)  ) )&
     &+FCLO4(ZDLO15)*&
     &( PXSL(KL0(JROF,JLEV,1)+3)-PXSL(KL0(JROF,JLEV,1)  ) )&
     &+FDCLO2(ZDLO15)*ZDLO1*&
     &( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
     &+FDCLO3(ZDLO15)*ZDLO1*&
     &( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
     &+FDCLO4(ZDLO15)*ZDLO1*&
     &( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )
    ZVALLO25=PXSL5(KL0(JROF,JLEV,2)  )&
     &+FCLO2(ZDLO25)*&
     &( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
     &+FCLO3(ZDLO25)*&
     &( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
     &+FCLO4(ZDLO25)*&
     &( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )
    ZVALLO2=PXSL(KL0(JROF,JLEV,2)  )&
     &+FCLO2(ZDLO25)*&
     &( Z12-PXSL(KL0(JROF,JLEV,2)  ) )&
     &+FCLO3(ZDLO25)*&
     &( Z22-PXSL(KL0(JROF,JLEV,2)  ) )&
     &+FCLO4(ZDLO25)*&
     &( PXSL(KL0(JROF,JLEV,2)+3)-PXSL(KL0(JROF,JLEV,2)  ) )&
     &+FDCLO2(ZDLO25)*ZDLO2*&
     &( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
     &+FDCLO3(ZDLO25)*ZDLO2*&
     &( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
     &+FDCLO4(ZDLO25)*ZDLO2*&
     &( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )
    ZVALLO35=PXSL5(KL0(JROF,JLEV,3)+1) + ZDLO35*&
     &( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )
    ZVALLO3=PXSL(KL0(JROF,JLEV,3)+1) + ZDLO35*&
     &( PXSL(KL0(JROF,JLEV,3)+2)-PXSL(KL0(JROF,JLEV,3)+1) )&
     &+ ZDLO3 *&
     &( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )

    PXF5(JROF,JLEV)= ZVALLO5  + ZCLA25 * (ZVALLO15-ZVALLO5 )&
     &+ ZCLA35 * (ZVALLO25-ZVALLO5 )&
     &+ ZCLA45 * (ZVALLO35-ZVALLO5 )
    PXF(JROF,JLEV)= ZVALLO  + ZCLA25 * (ZVALLO1-ZVALLO )&
     &+ ZCLA35 * (ZVALLO2-ZVALLO )&
     &+ ZCLA45 * (ZVALLO3-ZVALLO )&
     &+ ZCLA2 * (ZVALLO15-ZVALLO5 )&
     &+ ZCLA3 * (ZVALLO25-ZVALLO5 )&
     &+ ZCLA4 * (ZVALLO35-ZVALLO5 )

  ENDDO

ENDDO

RETURN
END SUBROUTINE LAIDDITL



