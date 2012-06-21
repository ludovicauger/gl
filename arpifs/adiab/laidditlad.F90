SUBROUTINE LAIDDITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX,KBUF,KBASE &
                 &,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,KL0 &
                 &,KINC,PZINC,PXSL5,PXF,PXF5)

#ifdef DOC
!**** *LAIDDITLAD - semi-LAgrangian scheme:    (adjoint version)
!                 BI-dimensional 12 points interpolations.
!     N.B.: Not to be confused with LAIDDIAD, which is used when the
!     interpolation point is NOT a function of the control variable!

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDITLAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KBUF,KBASE
!                      ,PDLAT,PCLA,PDLO,PDLAT5,PCLA5,PDLO5,KL0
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
! ----------------------- trajectory variables ----------------------------
!          PDLAT5  - latitudinal distance
!          PCLA5   - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO5   - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
! -------------------------------------------------------------------------
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          PXF     - interpolated variable.
!          PXSL5   - semi-lagrangian variable.   (trajectory)

!        OUTPUT:
!          KINC    - addresses for increments.
!          PZINC   - increments (saved for later).
!          PXF5    - interpolated variable.    (trajectory)

!        INPUT/OUTPUT:
!          PDLAT   - latitudinal distance [not used, not changed]
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.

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
!        Original : 98/10/16.
!        Modified 99-11-16 by C. Temperton: correct vectorization!      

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
INTEGER_M :: KBASE



!     INPUT:
REAL_B :: PDLAT5 (KPROMB,KFLEV)
REAL_B :: PCLA5 (KPROMB,KFLEV,2:4)
REAL_B :: PDLO5 (KPROMB,KFLEV,0:3)
INTEGER_M :: KL0(KPROMB,KFLEV,0:3)
REAL_B :: PXSL5(KPROMA*(KFLDX-KFLDN+1)*KBUF)
REAL_B :: PXF (KPROMB,KFLEV)
!     OUTPUT:
INTEGER_M :: KINC(KPROMB,KFLEV,12)
REAL_B :: PZINC(KPROMB,KFLEV,12)
REAL_B :: PXF5 (KPROMB,KFLEV)
!     INPUT/OUTPUT:
REAL_B :: PDLAT (KPROMB,KFLEV)
REAL_B :: PCLA (KPROMB,KFLEV,2:4)
REAL_B :: PDLO (KPROMB,KFLEV,0:3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: PD, Z115, Z125, Z215, Z225, ZCLA2, ZCLA25,&
          &ZCLA3, ZCLA35, ZCLA4, ZCLA45, ZDLAT5, ZDLO, &
          &ZDLO1, ZDLO15, ZDLO2, ZDLO25, ZDLO3, ZDLO35, &
          &ZDLO5, ZVALLO, ZVALLO1, ZVALLO15, ZVALLO2, &
          &ZVALLO25, ZVALLO3, ZVALLO35, ZVALLO5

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

!OCL NOVREC
  DO JROF=KSTART,KPROF

!     Computation of coordinates and distances (trajectory).

    ZDLAT5 =PDLAT5(JROF,JLEV)
    ZCLA25 =PCLA5(JROF,JLEV,2)
    ZCLA35 =PCLA5(JROF,JLEV,3)
    ZCLA45 =PCLA5(JROF,JLEV,4)

    ZDLO5  =PDLO5(JROF,JLEV,0)
    ZDLO15 =PDLO5(JROF,JLEV,1)
    ZDLO25 =PDLO5(JROF,JLEV,2)
    ZDLO35 =PDLO5(JROF,JLEV,3)

    Z115=PXSL5(KL0(JROF,JLEV,1)+1)
    Z215=PXSL5(KL0(JROF,JLEV,1)+2)
    Z125=PXSL5(KL0(JROF,JLEV,2)+1)
    Z225=PXSL5(KL0(JROF,JLEV,2)+2)

!        interpolation (TRAJECTORY).

    ZVALLO5 =PXSL5(KL0(JROF,JLEV,0)+1) + ZDLO5 *&
     &( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )
    ZVALLO15=PXSL5(KL0(JROF,JLEV,1)  )&
     &+FCLO2(ZDLO15)*&
     &( Z115-PXSL5(KL0(JROF,JLEV,1)  ) )&
     &+FCLO3(ZDLO15)*&
     &( Z215-PXSL5(KL0(JROF,JLEV,1)  ) )&
     &+FCLO4(ZDLO15)*&
     &( PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)  ) )
    ZVALLO25=PXSL5(KL0(JROF,JLEV,2)  )&
     &+FCLO2(ZDLO25)*&
     &( Z125-PXSL5(KL0(JROF,JLEV,2)  ) )&
     &+FCLO3(ZDLO25)*&
     &( Z225-PXSL5(KL0(JROF,JLEV,2)  ) )&
     &+FCLO4(ZDLO25)*&
     &( PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)  ) )
    ZVALLO35=PXSL5(KL0(JROF,JLEV,3)+1) + ZDLO35*&
     &( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )

!         May not need this, but keep it for now:
    PXF5(JROF,JLEV)= ZVALLO5  + ZCLA25 * (ZVALLO15-ZVALLO5 )&
     &+ ZCLA35 * (ZVALLO25-ZVALLO5 )&
     &+ ZCLA45 * (ZVALLO35-ZVALLO5 )

!        interpolation (adjoint).

    KINC(JROF,JLEV,1)=KBASE+KL0(JROF,JLEV,0)+1
    KINC(JROF,JLEV,2)=KBASE+KL0(JROF,JLEV,0)+2
    KINC(JROF,JLEV,3)=KBASE+KL0(JROF,JLEV,1)
    KINC(JROF,JLEV,4)=KBASE+KL0(JROF,JLEV,1)+1
    KINC(JROF,JLEV,5)=KBASE+KL0(JROF,JLEV,1)+2
    KINC(JROF,JLEV,6)=KBASE+KL0(JROF,JLEV,1)+3
    KINC(JROF,JLEV,7)=KBASE+KL0(JROF,JLEV,2)
    KINC(JROF,JLEV,8)=KBASE+KL0(JROF,JLEV,2)+1
    KINC(JROF,JLEV,9)=KBASE+KL0(JROF,JLEV,2)+2
    KINC(JROF,JLEV,10)=KBASE+KL0(JROF,JLEV,2)+3
    KINC(JROF,JLEV,11)=KBASE+KL0(JROF,JLEV,3)+1
    KINC(JROF,JLEV,12)=KBASE+KL0(JROF,JLEV,3)+2

    ZVALLO=(_ONE_-ZCLA25-ZCLA35-ZCLA45)*PXF(JROF,JLEV)
    ZVALLO1=ZCLA25*PXF(JROF,JLEV)
    ZVALLO2=ZCLA35*PXF(JROF,JLEV)
    ZVALLO3=ZCLA45*PXF(JROF,JLEV)

    ZCLA2=(ZVALLO15-ZVALLO5)*PXF(JROF,JLEV)
    ZCLA3=(ZVALLO25-ZVALLO5)*PXF(JROF,JLEV)
    ZCLA4=(ZVALLO35-ZVALLO5)*PXF(JROF,JLEV)

    PZINC(JROF,JLEV,1)=(_ONE_-ZDLO5)*ZVALLO
    PZINC(JROF,JLEV,2)=ZDLO5*ZVALLO
    ZDLO=ZVALLO*( PXSL5(KL0(JROF,JLEV,0)+2)-PXSL5(KL0(JROF,JLEV,0)+1) )

    PZINC(JROF,JLEV,3)=&
     &(_ONE_-FCLO2(ZDLO15)-FCLO3(ZDLO15)-FCLO4(ZDLO15))*ZVALLO1
    PZINC(JROF,JLEV,4)= FCLO2(ZDLO15)*ZVALLO1
    PZINC(JROF,JLEV,5)= FCLO3(ZDLO15)*ZVALLO1
    PZINC(JROF,JLEV,6)= FCLO4(ZDLO15)*ZVALLO1
    ZDLO1=((Z115-PXSL5(KL0(JROF,JLEV,1)))*FDCLO2(ZDLO15)&
     &+(Z215-PXSL5(KL0(JROF,JLEV,1)))*FDCLO3(ZDLO15)&
     &+(PXSL5(KL0(JROF,JLEV,1)+3)-PXSL5(KL0(JROF,JLEV,1)))&
     &*FDCLO4(ZDLO15)) * ZVALLO1

    PZINC(JROF,JLEV,7)=&
     &(_ONE_-FCLO2(ZDLO25)-FCLO3(ZDLO25)-FCLO4(ZDLO25))*ZVALLO2
    PZINC(JROF,JLEV,8)=FCLO2(ZDLO25)*ZVALLO2
    PZINC(JROF,JLEV,9)=FCLO3(ZDLO25)*ZVALLO2
    PZINC(JROF,JLEV,10)=FCLO4(ZDLO25)*ZVALLO2
    ZDLO2=((Z125-PXSL5(KL0(JROF,JLEV,2)))*FDCLO2(ZDLO25)&
     &+(Z225-PXSL5(KL0(JROF,JLEV,2)))*FDCLO3(ZDLO25)&
     &+(PXSL5(KL0(JROF,JLEV,2)+3)-PXSL5(KL0(JROF,JLEV,2)))&
     &*FDCLO4(ZDLO25)) * ZVALLO2

    PZINC(JROF,JLEV,11)=(_ONE_-ZDLO35)*ZVALLO3
    PZINC(JROF,JLEV,12)=ZDLO35*ZVALLO3
    ZDLO3=ZVALLO3*( PXSL5(KL0(JROF,JLEV,3)+2)-PXSL5(KL0(JROF,JLEV,3)+1) )

    PCLA(JROF,JLEV,2)=PCLA(JROF,JLEV,2)+ZCLA2
    PCLA(JROF,JLEV,3)=PCLA(JROF,JLEV,3)+ZCLA3
    PCLA(JROF,JLEV,4)=PCLA(JROF,JLEV,4)+ZCLA4

    PDLO(JROF,JLEV,0)=PDLO(JROF,JLEV,0)+ZDLO
    PDLO(JROF,JLEV,1)=PDLO(JROF,JLEV,1)+ZDLO1
    PDLO(JROF,JLEV,2)=PDLO(JROF,JLEV,2)+ZDLO2
    PDLO(JROF,JLEV,3)=PDLO(JROF,JLEV,3)+ZDLO3

  ENDDO
ENDDO

RETURN
END SUBROUTINE LAIDDITLAD



