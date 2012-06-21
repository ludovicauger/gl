SUBROUTINE LAIDLIC(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                  &,KFLDN,KFLDX &
                  &,PDLAT,PDLO,KL0 &
                  &,PXSL,PXF)

#ifdef DOC
!**** *LAIDLIC  -  semi-LAgrangian scheme:
!                 Bilinear horizontal interpolations for one variable.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAIDLIC(KPROMA,KPROMB,KSTART,KPROF,KFLEV
!                       ,KFLDN,KFLDX
!                       ,PDLAT,PDLO,KL0
!                       ,PXSL,PXF)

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
!        Drasco Vasiljevic, Ad Stoffelen  ECMWF    16/08/93   :
!                            -   After LAIDLI, but closest point
!     E.Andersson 96-07-08 : Fujitsu vectorisation
!     E.Andersson 98-08-18 : Correction of bug, which caused interpolated
!                            SSMI CLW to be zero everywhere.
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
REAL_B,INTENT(IN)    :: PDLAT(KPROMB)
REAL_B,INTENT(IN)    :: PDLO(KPROMB,1:2)
INTEGER_M,INTENT(IN) :: KL0(KPROMB,2,2)
REAL_B,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1))

! * OUTPUT:
REAL_B,INTENT(OUT)   :: PXF (KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL INTEGER ARRAYS:
INTEGER_M :: IPOINT(KPROMB)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IOFF, IPNT1, IPNT2, JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZDLAT, ZDLO1, ZDLO2, ZW11, ZW12, ZW21, ZW22, ZWMAX


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

!        1.1   Computation of coordinates and distances.

DO JROF=KSTART,KPROF
  ZDLAT =PDLAT(JROF)

  ZDLO1 =PDLO(JROF,1)
  ZDLO2 =PDLO(JROF,2)

  ZW11 = (_ONE_-ZDLO1)*(_ONE_-ZDLAT)
  ZW12 =     ZDLO1 *(_ONE_-ZDLAT)
  ZW21 = (_ONE_-ZDLO2)*    ZDLAT
  ZW22 =     ZDLO2 *    ZDLAT
  ZWMAX = MAX(ZW11,ZW12,ZW21,ZW22)

!        1.2   Pick nearest point

  IF(ZWMAX == ZW11)THEN
    IPNT1 = 1
    IPNT2 = 1
  ELSEIF(ZWMAX == ZW12)THEN
    IPNT1 = 1
    IPNT2 = 2
  ELSEIF(ZWMAX == ZW21)THEN
    IPNT1 = 2
    IPNT2 = 1
  ELSE
    IPNT1 = 2
    IPNT2 = 2
  ENDIF
  IPOINT(JROF)=KL0(JROF,IPNT1,IPNT2)
ENDDO

DO JLEV=1,KFLEV
  IOFF=(JLEV-1)*KPROMA
  DO JROF=KSTART,KPROF
    PXF(JROF,JLEV) = PXSL(IPOINT(JROF)+IOFF)
  ENDDO
ENDDO

RETURN
END SUBROUTINE LAIDLIC



