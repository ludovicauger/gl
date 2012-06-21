SUBROUTINE LAIDDIOBS(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                 &,KFLDN,KFLDX,KBUF &
                 &,PCLA,PDLO,KL0,LDTDLX,KDLX &
                 &,PXSL,PXF)

#ifdef DOC
!**** *LAIDDIOBS  -  semi-LAgrangian scheme:
!                 BI-dimensional 12 points interpolations.

!     Purpose.
!     --------
!       Performs bi-dimensional 12 points interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAIDDIOBS(KPROMA,KPROMB,KSTART,KPROF,KFLEV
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
!        K. YESSAD, after the subroutine LAGINT2
!        written by Maurice IMBARD, Alain CRAPLET and Michel ROCHAS
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : FEBRUARY 1992.
!        Modification : JANV 1993: K. YESSAD
!                       (set up interpolated term to 0 if useless).

!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KBUF
INTEGER_M :: KDLX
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
REAL_B :: PCLA (KPROMB,2:4)
REAL_B :: PDLO (KPROMB,0:3)
INTEGER_M :: KL0(KPROMB,0:3,0:3)
REAL_B :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
REAL_B :: PXF (KPROMB,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IP01, IP02, IP10, IP11, IP12, IP13, IP20,&
             &IP21, IP22, IP23, IP31, IP32, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: PD, ZCLA2, ZCLA3, ZCLA4, ZDLO, ZDLO1, ZDLO2,&
          &ZDLO3, ZVALLO, ZVALLO1, ZVALLO2, ZVALLO3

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


  DO JROF=KSTART,KPROF

    ZCLA2 = PCLA(JROF,2)
    ZCLA3 = PCLA(JROF,3)
    ZCLA4 = PCLA(JROF,4)

    ZDLO  = PDLO(JROF,0)
    ZDLO1 = PDLO(JROF,1)
    ZDLO2 = PDLO(JROF,2)
    ZDLO3 = PDLO(JROF,3)

    IP31 = KL0(JROF,3,1)+(JLEV-1)*KPROMA
    IP32 = KL0(JROF,3,2)+(JLEV-1)*KPROMA
    IP20 = KL0(JROF,2,0)+(JLEV-1)*KPROMA
    IP21 = KL0(JROF,2,1)+(JLEV-1)*KPROMA
    IP22 = KL0(JROF,2,2)+(JLEV-1)*KPROMA
    IP23 = KL0(JROF,2,3)+(JLEV-1)*KPROMA
    IP10 = KL0(JROF,1,0)+(JLEV-1)*KPROMA
    IP11 = KL0(JROF,1,1)+(JLEV-1)*KPROMA
    IP12 = KL0(JROF,1,2)+(JLEV-1)*KPROMA
    IP13 = KL0(JROF,1,3)+(JLEV-1)*KPROMA
    IP01 = KL0(JROF,0,1)+(JLEV-1)*KPROMA
    IP02 = KL0(JROF,0,2)+(JLEV-1)*KPROMA


!        interpolation.

    ZVALLO =PXSL(IP01) + ZDLO * ( PXSL(IP02)-PXSL(IP01) )
    ZVALLO1=PXSL(IP10)&
     &+FCLO2(ZDLO1)*( PXSL(IP11)-PXSL(IP10) )&
     &+FCLO3(ZDLO1)*( PXSL(IP12)-PXSL(IP10) )&
     &+FCLO4(ZDLO1)*( PXSL(IP13)-PXSL(IP10) )
    ZVALLO2=PXSL(IP20)&
     &+FCLO2(ZDLO2)*( PXSL(IP21)-PXSL(IP20) )&
     &+FCLO3(ZDLO2)*( PXSL(IP22)-PXSL(IP20) )&
     &+FCLO4(ZDLO2)*( PXSL(IP23)-PXSL(IP20) )
    ZVALLO3=PXSL(IP31) + ZDLO3*( PXSL(IP32)-PXSL(IP31) )

    PXF(JROF,JLEV)= ZVALLO  + ZCLA2 * (ZVALLO1-ZVALLO )&
     &+ ZCLA3 * (ZVALLO2-ZVALLO )&
     &+ ZCLA4 * (ZVALLO3-ZVALLO )

  ENDDO

ENDDO

RETURN
END SUBROUTINE LAIDDIOBS
