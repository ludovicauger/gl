SUBROUTINE MVECTR(KN,KLEV,PU,PB0,PALP,PAA,PD)

!   Purpose: 
!   -------
!      Solution of  2x2 block tridiagonal matrix equation


!   Author:
!   -------
!     M. Tolstykh
!
!     Modifications.
!     --------------
!        Original  : 04/1996 
!        M. Tolstykh (02/2002): Some optimizations

!  INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KN

REAL_B,INTENT(IN) :: PD(KLEV,KN),PB0(KLEV,4)
REAL_B,INTENT(IN) :: PALP(KLEV,8,KN)
REAL_B,INTENT(IN) :: PAA(KN)
!  OUTPUT:
REAL_B,INTENT(OUT) :: PU(2,KLEV,KN)
!  LOCAL:
REAL_B :: ZBT(2,KLEV,KN)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JJ, JK

!     LOCAL REAL SCALARS
REAL_B :: ZDET, ZV1, ZV2


DO JK = 1, KLEV
  ZDET = _ONE_/(PB0(JK,1)*PB0(JK,4)-PB0(JK,2)*PB0(JK,3))
  ZBT(1,JK,1) = PB0(JK,4)*PD(JK,1) * ZDET
  ZBT(2,JK,1) = -PB0(JK,3)*PD(JK,1) * ZDET
ENDDO

DO JJ = 2, KN-1
  DO JK = 1, KLEV
    ZV1 = -PAA(JJ)*ZBT(1,JK,JJ-1) + PD(JK,JJ)
    ZV2 = -PAA(JJ)*ZBT(2,JK,JJ-1)
    ZBT(1,JK,JJ) = PALP(JK,8,JJ)*ZV1 - PALP(JK,6,JJ)*ZV2
    ZBT(2,JK,JJ) = -PALP(JK,7,JJ)*ZV1 + PALP(JK,5,JJ)*ZV2
  ENDDO
ENDDO

DO JK = 1, KLEV
  ZV1 = -PAA(KN)*ZBT(1,JK,KN-1) + PD(JK,KN)
  ZV2 = -PAA(KN)*ZBT(2,JK,KN-1)
  PU(1,JK,KN) = PALP(JK,8,KN)*ZV1 - PALP(JK,6,KN)*ZV2
  PU(2,JK,KN) = -PALP(JK,7,KN)*ZV1 + PALP(JK,5,KN)*ZV2
ENDDO

DO JJ = KN-1, 1, -1
  DO JK = 1, KLEV
    PU(1,JK,JJ) = PALP(JK,1,JJ)*PU(1,JK,JJ+1)&
     &+ PALP(JK,2,JJ)*PU(2,JK,JJ+1) + ZBT(1,JK,JJ)
    PU(2,JK,JJ) = PALP(JK,3,JJ)*PU(1,JK,JJ+1)&
     &+ PALP(JK,4,JJ)*PU(2,JK,JJ+1) + ZBT(2,JK,JJ)
  ENDDO
ENDDO

! ----------------------------------------------------------

RETURN
END SUBROUTINE MVECTR



