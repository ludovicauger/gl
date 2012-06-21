SUBROUTINE LAIDLICA(KPROMA,KPROMB,KSTART,KPROF,KFLEV &
                    &,KFLDN,KFLDX &
                    &,PDLAT,PDLO,KL0 &
                    &,PXSL,PXF)

#ifdef DOC
!**** *LAIDLICA  -  semi-LAgrangian scheme:
!                 Bilinear horizontal interpolations for one variable.
!                 Adjoint code of LAIDLIC.

!     Purpose.
!     --------
!       Performs bilinear horizontal interpolations for one variable.

!**   Interface.
!     ----------
!        *CALL* *LAIDLICA(KPROMA,KPROMB,KSTART,KPROF,KFLEV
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

!        INPUT/OUTPUT:
!          PXSL    - semi-lagrangian variable.

!        INPUT:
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
!     E.Andersson 96-07-08 : Fujitsu vectorisation
!     ------------------------------------------------------------------
#endif
!     INPUT:

#include "tsmbkind.h"

IMPLICIT NONE

! * DUMMY:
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
REAL_B,INTENT(INOUT) :: PXSL(KPROMA*(KFLDX-KFLDN+1))
REAL_B,INTENT(IN)    :: PXF (KPROMB,KFLEV)

!     ------------------------------------------------------------------

! * LOCAL REAL ARRAYS:
REAL_B :: ZW   (KPROMB,2,2)
REAL_B :: ZWMAX(KPROMB)

! * LOCAL INTEGER SCALARS:
INTEGER_M :: ILEV, IPNT1, IPNT2, JLEV, JROF

! * LOCAL REAL SCALARS:
REAL_B :: ZDLAT, ZDLO1, ZDLO2


!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

!        1.1   Computation of coordinates and distances.
!              Lat and Lon are not allowed to vary with jlev!

ILEV=1
DO JROF=KSTART,KPROF
  ZDLAT =PDLAT(JROF,ILEV)

  ZDLO1 =PDLO(JROF,ILEV,1)
  ZDLO2 =PDLO(JROF,ILEV,2)

  ZW(JROF,1,1) = (_ONE_-ZDLO1)*(_ONE_-ZDLAT)
  ZW(JROF,1,2) =     ZDLO1 *(_ONE_-ZDLAT)
  ZW(JROF,2,1) = (_ONE_-ZDLO2)*    ZDLAT
  ZW(JROF,2,2) =     ZDLO2 *    ZDLAT
  ZWMAX(JROF) = MAX(ZW(JROF,1,1),ZW(JROF,1,2),ZW(JROF,2,1),ZW(JROF,2,2))
ENDDO

!        1.2   Pick nearest point

DO JROF=KSTART,KPROF
  IF(ZWMAX(JROF) == ZW(JROF,1,1) )THEN
    IPNT1 = 1
    IPNT2 = 1
  ELSEIF(ZWMAX(JROF) == ZW(JROF,1,2) )THEN
    IPNT1 = 1
    IPNT2 = 2
  ELSEIF(ZWMAX(JROF) == ZW(JROF,2,1) )THEN
    IPNT1 = 2
    IPNT2 = 1
  ELSEIF(ZWMAX(JROF) == ZW(JROF,2,2) )THEN
    IPNT1 = 2
    IPNT2 = 2
  ENDIF

!OCL NOVREC
  DO JLEV=1,KFLEV
    PXSL(KL0(JROF,JLEV,IPNT1)+IPNT2)=&
     &PXSL(KL0(JROF,JLEV,IPNT1)+IPNT2)+PXF(JROF,JLEV)
  ENDDO
ENDDO

RETURN
END SUBROUTINE LAIDLICA



