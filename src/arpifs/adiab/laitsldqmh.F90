SUBROUTINE LAITSLDQMH(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PCLA,PDLO,KL0,PDVER,PVINTW,&
 & PALFA,PXSL,POUT)  

#ifdef DOC
!**** *LAITSLDQMH  -  semi-LAgrangian scheme:
!                  Combination of a TRI-dimensional 32 points interpolation
!                  with horizontally quasi-monotone interpolations
!                  and a more diffusive interpolation in the SLHD scheme.

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *LAITSLDQMH(...)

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
!          PCLA    - weights (distances) for horizontal cubic interpolation
!                    on a same latitude.
!          PDLO    - weights (distances) for horizontal cubic interpolation
!                    on a same longitude.
!          KL0     - index of the four western points
!                    of the 16 points interpolation grid.
!          PDVER   - weights for linear vertical interpolation
!          PVINTW  - weights for cubic vertical interpolation
!          PALFA   - function controlling mergence.
!          PXSL    - semi-lagrangian variable.

!        OUTPUT:
!          POUT    - interpolated variable, first by a 32 points interpolation,
!                    then corrected by diffusion.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINB.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. YESSAD + F VANA
!        METEO-FRANCE, CNRM/GMAP.

!     Modifications.
!     --------------
!        Original : MAY 2004.
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDN 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLDX 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLAT(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLA(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDLO(KPROMB,KFLEV,0:3) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KL0(KPROMB,KFLEV,0:3) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDVER(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVINTW(KPROMB,KFLEV,2:4) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PALFA(KPROMB,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXSL(KPROMA*(KFLDX-KFLDN+1)) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: POUT(KPROMB,KFLEV) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZOUTM(KPROMB,KFLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ladiff.intfb.h"
#include "laitli_hd.intfb.h"
#include "laitqmh.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITSLDQMH',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

! * First do a quasi-monotonous 32-points interpolation (result in POUT).
CALL LAITQMH(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PCLA,PDLO,KL0,PDVER,PVINTW,&
 & PXSL,POUT)  

! * Do then a "diffusive" trilinear interpolation (result in ZOUTM).
CALL LAITLI_HD(KPROMA,KPROMB,KSTART,KPROF,KFLEV,&
 & KFLDN,KFLDX,&
 & PDLAT,PDLO,KL0,PDVER,&
 & PXSL,ZOUTM)  

! * Do a linear combination between the two interpolated quantities
!   (final result in POUT).
CALL LADIFF(KSTART,KPROF,KPROMB,KFLEV,PALFA,ZOUTM,POUT)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAITSLDQMH',1,ZHOOK_HANDLE)
END SUBROUTINE LAITSLDQMH
