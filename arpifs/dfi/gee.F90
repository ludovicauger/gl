FUNCTION GEE(KL,KN)


#include "tsmbkind.h"

USE YOMOPF   , ONLY : AD       ,AX       ,AY       ,GRID     ,R2PI

#ifdef DOC

!**** *GEE* -  Used by Remez exchange algorithm

!  Explicit arguments :  KL (Input) :  reference/current index
!  -------------------   KN (Input) :  number of points

!  Implicit arguments :  GRID , AD , AX , AY (Input)
!  -------------------   ( common YOMOPF )

!  Modifications :
!  -------------
!      G. Radnoti : 93-01-20  copy and adaptation
!      D. Giard   : 95-04-07  splitting,doctor form,single precision

!----------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KL
INTEGER_M :: KN



REAL_B :: GEE

!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL REAL SCALARS
REAL_B :: ZE, ZN, ZT, ZX


ZX = COS(R2PI*GRID(KL))
ZN = _ZERO_
ZE = _ZERO_
DO J =1,KN
  ZT = AD(J)/(ZX-AX(J))
  ZN = ZN+ZT
  ZE = ZE+ZT*AY(J)
ENDDO
GEE = ZE/ZN

RETURN
END FUNCTION GEE
