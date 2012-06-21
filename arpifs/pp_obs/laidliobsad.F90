SUBROUTINE LAIDLIOBSAD(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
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

USE YOMPLDSW , ONLY : LOPT_SCALAR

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

REAL_B :: PDLAT(KPROMB)
REAL_B :: PDLO (KPROMB,1:2)
INTEGER_M :: KL0(KPROMB,2,2)
REAL_B :: PXSL(KPROMA*(KFLDX-KFLDN+1)*KBUF)
!     OUTPUT:
REAL_B :: PXF (KPROMB,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IP11, IP12, IP21, IP22, JLEV, JROF

!     LOCAL REAL SCALARS
REAL_B :: ZDLAT, ZDLO1, ZDLO2, ZVALL01, ZVALL02


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

IF(LOPT_SCALAR)THEN
  CALL GSTATS(1085,0)
!$OMP PARALLEL DO PRIVATE(JLEV,JROF,ZDLAT,ZDLO1,ZDLO2,ZVALL01,ZVALL02) &
!$OMP&            PRIVATE(IP11,IP12,IP21,IP22)
  DO JLEV=1,KFLEV
    DO JROF=KSTART,KPROF

!     Computation of coordinates and distances.

      ZDLAT = PDLAT(JROF)
  
      ZDLO1 = PDLO(JROF,1)
      ZDLO2 = PDLO(JROF,2)

!     Interpolation.

      ZVALL01 = (_ONE_-ZDLAT)*PXF(JROF,JLEV)
      ZVALL02 = ZDLAT*PXF(JROF,JLEV)

      IP11 = KL0(JROF,1,1)+(JLEV-1)*KPROMA
      IP12 = KL0(JROF,1,2)+(JLEV-1)*KPROMA
      IP21 = KL0(JROF,2,1)+(JLEV-1)*KPROMA
      IP22 = KL0(JROF,2,2)+(JLEV-1)*KPROMA

      PXSL(IP11) = PXSL(IP11)+(_ONE_-ZDLO1)*ZVALL01
      PXSL(IP12) = PXSL(IP12)+ZDLO1     *ZVALL01
      PXSL(IP21) = PXSL(IP21)+(_ONE_-ZDLO2)*ZVALL02
      PXSL(IP22) = PXSL(IP22)+ZDLO2     *ZVALL02

    ENDDO
  ENDDO
!$OMP END PARALLEL DO
  CALL GSTATS(1085,1)

ELSE

  DO JROF=KSTART,KPROF
!DIR$ IVDEP
!OCL NOVREC
    DO JLEV=1,KFLEV

!     Computation of coordinates and distances.

      ZDLAT = PDLAT(JROF)

      ZDLO1 = PDLO(JROF,1)
      ZDLO2 = PDLO(JROF,2)

!     Interpolation.

      ZVALL01 = (_ONE_-ZDLAT)*PXF(JROF,JLEV)
      ZVALL02 = ZDLAT*PXF(JROF,JLEV)

      IP11 = KL0(JROF,1,1)+(JLEV-1)*KPROMA
      IP12 = KL0(JROF,1,2)+(JLEV-1)*KPROMA
      IP21 = KL0(JROF,2,1)+(JLEV-1)*KPROMA
      IP22 = KL0(JROF,2,2)+(JLEV-1)*KPROMA

      PXSL(IP11) = PXSL(IP11)+(_ONE_-ZDLO1)*ZVALL01
      PXSL(IP12) = PXSL(IP12)+ZDLO1     *ZVALL01
      PXSL(IP21) = PXSL(IP21)+(_ONE_-ZDLO2)*ZVALL02
      PXSL(IP22) = PXSL(IP22)+ZDLO2     *ZVALL02

    ENDDO
  ENDDO
ENDIF

RETURN
END SUBROUTINE LAIDLIOBSAD
