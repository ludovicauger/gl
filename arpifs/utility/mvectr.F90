SUBROUTINE MVECTR(KN,KLEV,PU,PB0,PALP,PD)

!   Purpose: 
!   -------
!      Solution of  2x2 block tridiagonal matrix equation


!   Author:
!   -------
!     M. Tolstykh, 04/1996

!  INPUT:

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLEV
INTEGER_M :: KN

REAL_B :: PD(KLEV,KN),PB0(KLEV,4)
REAL_B :: PALP(9,KLEV,KN)
!  OUTPUT:
REAL_B :: PU(2,KLEV,KN)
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
    ZV1 = -PALP(5,JK,JJ)*ZBT(1,JK,JJ-1) + PD(JK,JJ)
    ZV2 = -PALP(5,JK,JJ)*ZBT(2,JK,JJ-1)
    ZBT(1,JK,JJ) = PALP(9,JK,JJ)*ZV1 - PALP(7,JK,JJ)*ZV2
    ZBT(2,JK,JJ) = -PALP(8,JK,JJ)*ZV1 + PALP(6,JK,JJ)*ZV2
  ENDDO
ENDDO

DO JK = 1, KLEV
  ZV1 = -PALP(5,JK,KN)*ZBT(1,JK,KN-1) + PD(JK,KN)
  ZV2 = -PALP(5,JK,KN)*ZBT(2,JK,KN-1)
  PU(1,JK,KN) = PALP(9,JK,KN)*ZV1 - PALP(7,JK,KN)*ZV2
  PU(2,JK,KN) = -PALP(8,JK,KN)*ZV1 + PALP(6,JK,KN)*ZV2
ENDDO

DO JJ = KN-1, 1, -1
  DO JK = 1, KLEV
    PU(1,JK,JJ) = PALP(1,JK,JJ)*PU(1,JK,JJ+1)&
     &+ PALP(2,JK,JJ)*PU(2,JK,JJ+1) + ZBT(1,JK,JJ)
    PU(2,JK,JJ) = PALP(3,JK,JJ)*PU(1,JK,JJ+1)&
     &+ PALP(4,JK,JJ)*PU(2,JK,JJ+1) + ZBT(2,JK,JJ)
  ENDDO
ENDDO

! ----------------------------------------------------------

RETURN
END SUBROUTINE MVECTR



