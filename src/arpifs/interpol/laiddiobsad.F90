   SUBROUTINE LAIDDIOBSAD(KPROMA,KFIELDS,PCLA,PDLO,PCLO,KL0,PRE,POST)

!**** *LAIDDIOBSAD-  Observation interpolator:
!                    BI-dimensional 12 points interpolations (adjoint)

!     Purpose.
!     --------
!       Performs AD of bi-dimensional 12 points interpolations.
!       The position of the interpolation point and the weights
!        are considered as constants (they are not differentiated).

!     Author.
!     -------
!        D. Vasiljevic

!     Modifications.
!     --------------
!        Original : 20/05/92
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        F. Vana    20-Aug-2008 adapted to weights driven interp. dataflow
!        A. Geer    09-Jan-2012 Make dimensions of PXF consistent dith direct/TL
! J. Hague / A. Geer 30-May-2012 GOM rewrite
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

! arp/ifs dependencies to be solved later.
USE YOMPLDSW , ONLY : LOPT_SCALAR

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)  :: KPROMA  ! horizontal dimension for grid-point quantities.
INTEGER(KIND=JPIM),INTENT(IN)  :: KFIELDS ! number of fields
REAL(KIND=JPRB)   ,INTENT(IN)  :: PCLA(1:3) ! weights (distances) for horizontal interpolation on same latitude.
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDLO(0:3) ! distances for horizontal linear interpolations in longitude (latitude rows 0, 3)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PCLO(1:3,2) ! weights for horizontal cubic interpolations in longitude (latitude rows 1, 2)
INTEGER(KIND=JPIM),INTENT(IN)  :: KL0(0:3,0:3) ! indices of the four western points of the 16 points interpolation grid.
REAL(KIND=JPRB)   ,INTENT(OUT) :: PRE(KPROMA,KFIELDS) ! adjoints on the model grid
REAL(KIND=JPRB)   ,INTENT(IN)  :: POST(KFIELDS) ! adjoints at the observation point      

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IP01, IP02, IP10, IP11, IP12, IP13, IP20,&
 & IP21, IP22, IP23, IP31, IP32

REAL(KIND=JPRB) :: Z0(KFIELDS), Z1(KFIELDS), Z2(KFIELDS), Z3(KFIELDS)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDDIOBSAD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------

!IF(LOPT_SCALAR)THEN

  Z0(:) = POST(:)*(1.0_JPRB-PCLA(1)-PCLA(2)-PCLA(3))
  Z1(:) = POST(:)*PCLA(1)
  Z2(:) = POST(:)*PCLA(2)
  Z3(:) = POST(:)*PCLA(3)

  IP31 = KL0(3,1)
  IP32 = KL0(3,2)
  IP20 = KL0(2,0)
  IP21 = KL0(2,1)
  IP22 = KL0(2,2)
  IP23 = KL0(2,3)
  IP10 = KL0(1,0)
  IP11 = KL0(1,1)
  IP12 = KL0(1,2)
  IP13 = KL0(1,3)
  IP01 = KL0(0,1)
  IP02 = KL0(0,2)

  PRE(IP31,:) = PRE(IP31,:) + Z3(:)*(1.0_JPRB-PDLO(3))
  PRE(IP32,:) = PRE(IP32,:) + Z3(:)*PDLO(3)

  PRE(IP20,:) = PRE(IP20,:) + Z2(:)*(1.0_JPRB &
    & -PCLO(1,2)-PCLO(2,2)-PCLO(3,2))
  PRE(IP21,:) = PRE(IP21,:) + Z2(:)*PCLO(1,2)
  PRE(IP22,:) = PRE(IP22,:) + Z2(:)*PCLO(2,2)
  PRE(IP23,:) = PRE(IP23,:) + Z2(:)*PCLO(3,2)

  PRE(IP10,:) = PRE(IP10,:) + Z1(:)*(1.0_JPRB &
    & -PCLO(1,1)-PCLO(2,1)-PCLO(3,1))
  PRE(IP11,:) = PRE(IP11,:) + Z1(:)*PCLO(1,1)
  PRE(IP12,:) = PRE(IP12,:) + Z1(:)*PCLO(2,1)
  PRE(IP13,:) = PRE(IP13,:) + Z1(:)*PCLO(3,1)

  PRE(IP01,:) = PRE(IP01,:) + Z0(:)*(1.0_JPRB-PDLO(0))
  PRE(IP02,:) = PRE(IP02,:) + Z0(:)*PDLO(0)

!ELSE
!  CALL ABOR1("Rewrite by J.Hague/A.Geer. Is the new code above OK for vector processors too?")
!ENDIF
!test and ABORT removed : this part of code is also OK on meteo-france SX9

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('LAIDDIOBSAD',1,ZHOOK_HANDLE)
END SUBROUTINE LAIDDIOBSAD

