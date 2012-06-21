SUBROUTINE LAIDQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX,KBUF &
                 &,PDLAT,PCLA,PDLO,KL0,LDTDLX,KDLX &
                 &,PXSL,PXF)

#ifdef DOC
!**** *LAIDDI  -  semi-LAgrangian scheme:
!                 BI-dimensional 12 points interpolations
!                 using quasi-monotone scheme.

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDQM(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                      ,KFLDN,KFLDX,KBUF
!                      ,PCLA,PDLO,KL0,LDTDLX,KDLX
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
!          PDLAT   - latitudinal distance
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!          LDTDLX  - .T.: test of useless interpolation is made.
!                    .F.: interpolation already made.
!          KDLX    - for the package of latitudes considered, and level JLEV:
!                     KDLX(JLEV)=0: all origin points O' verify level(O')=JLEV.
!                     KDLX(JLEV)>0: level(O') may be different from JLEV.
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
!        M. HORTAL, ECMWF, after the subroutine LAIDDI

!     Modifications.
!     --------------
!        Original : SEPTEMBER 1994.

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

!     DUMMY LOGICAL SCALARS
LOGICAL LDTDLX



!     INPUT:
REAL_B :: PDLAT (KPROMB,KFLEV)
REAL_B :: PCLA (KPROMB,KFLEV,2:4)
REAL_B :: PDLO (KPROMB,KFLEV,0:3)
INTEGER_M :: KL0(KPROMB,KFLEV,0:3)
INTEGER_M :: KDLX(KFLEV)
REAL_B :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
REAL_B :: PXF (KPROMB,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: PD, Z11, Z12, Z21, Z22, ZCLA2, ZCLA3, ZCLA4,&
          &ZDLAT, ZDLO, ZDLO1, ZDLO2, ZDLO3, ZMAXX1, &
          &ZMAXX2, ZMAXY, ZMINX1, ZMINX2, ZMINY, ZVALLO, &
          &ZVALLO1, ZVALLO2, ZVALLO3

!     LOCAL REAL FUNCTIONS
REAL_B :: FCLO1
REAL_B :: FCLO2
REAL_B :: FCLO3
REAL_B :: FCLO4


!     FUNCTIONS:
FCLO1(PD)=-PD*(PD-_ONE_)*(PD-_TWO_)/6._JPRB
FCLO2(PD)= _HALF_*(PD+_ONE_)*(PD-_TWO_)*(PD-_ONE_)
FCLO3(PD)=-_HALF_*(PD+_ONE_)*(PD-_TWO_)* PD
FCLO4(PD)=PD*(PD-_ONE_)*(PD+_ONE_)/6._JPRB

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


DO JLEV=1,KFLEV

  IF (LDTDLX.AND.KDLX(JLEV) == 0) THEN

!        Useless interpolation (quantity later multiplied by 0).
    DO JROF=KSTART,KPROF
      PXF(JROF,JLEV)=_ZERO_
    ENDDO

  ELSE

    DO JROF=KSTART,KPROF

      ZDLAT =PDLAT(JROF,JLEV)
      ZCLA2 =PCLA(JROF,JLEV,2)
      ZCLA3 =PCLA(JROF,JLEV,3)
      ZCLA4 =PCLA(JROF,JLEV,4)

      ZDLO  =PDLO(JROF,JLEV,0)
      ZDLO1 =PDLO(JROF,JLEV,1)
      ZDLO2 =PDLO(JROF,JLEV,2)
      ZDLO3 =PDLO(JROF,JLEV,3)

      Z11=PXSL(KL0(JROF,JLEV,1)+1)
      Z21=PXSL(KL0(JROF,JLEV,1)+2)
      Z12=PXSL(KL0(JROF,JLEV,2)+1)
      Z22=PXSL(KL0(JROF,JLEV,2)+2)

!        interpolation.

      ZVALLO =PXSL(KL0(JROF,JLEV,0)+1) + ZDLO *&
       &( PXSL(KL0(JROF,JLEV,0)+2)-PXSL(KL0(JROF,JLEV,0)+1) )
      ZVALLO1=PXSL(KL0(JROF,JLEV,1)  )&
       &+FCLO2(ZDLO1)*&
       &( Z11-PXSL(KL0(JROF,JLEV,1)  ) )&
       &+FCLO3(ZDLO1)*&
       &( Z21-PXSL(KL0(JROF,JLEV,1)  ) )&
       &+FCLO4(ZDLO1)*&
       &( PXSL(KL0(JROF,JLEV,1)+3)-PXSL(KL0(JROF,JLEV,1)  ) )
      ZMAXX1=MAX(Z11,Z21)
      ZMINX1=MIN(Z11,Z21)
      ZVALLO1=MAX(ZMINX1,MIN(ZMAXX1,ZVALLO1))
      ZVALLO2=PXSL(KL0(JROF,JLEV,2)  )&
       &+FCLO2(ZDLO2)*&
       &( Z12-PXSL(KL0(JROF,JLEV,2)  ) )&
       &+FCLO3(ZDLO2)*&
       &( Z22-PXSL(KL0(JROF,JLEV,2)  ) )&
       &+FCLO4(ZDLO2)*&
       &( PXSL(KL0(JROF,JLEV,2)+3)-PXSL(KL0(JROF,JLEV,2)  ) )
      ZMAXX2=MAX(Z12,Z22)
      ZMINX2=MIN(Z12,Z22)
      ZVALLO2=MAX(ZMINX2,MIN(ZMAXX2,ZVALLO2))
      ZVALLO3=PXSL(KL0(JROF,JLEV,3)+1) + ZDLO3*&
       &( PXSL(KL0(JROF,JLEV,3)+2)-PXSL(KL0(JROF,JLEV,3)+1) )

      PXF(JROF,JLEV)= ZVALLO  + ZCLA2 * (ZVALLO1-ZVALLO )&
       &+ ZCLA3 * (ZVALLO2-ZVALLO )&
       &+ ZCLA4 * (ZVALLO3-ZVALLO )
      ZMAXY=MAX(ZVALLO1,ZVALLO2)
      ZMINY=MIN(ZVALLO1,ZVALLO2)
      PXF(JROF,JLEV)=MAX(ZMINY,MIN(ZMAXY,PXF(JROF,JLEV)))

    ENDDO

  ENDIF

ENDDO

RETURN
END SUBROUTINE LAIDQM



