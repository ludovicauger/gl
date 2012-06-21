FUNCTION SHADE(PHI,SIGMA)

!***  DETERMINE SHADOW FACTOR BY WAVES


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     PHI            REAL         LOOK ANGLE
!     SIGMA          REAL         MEAN SQUARE SLOPE SEA SURFACE

!----------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: PHI
REAL_B :: SIGMA

REAL_B :: SHADE

!     LOCAL REAL SCALARS
REAL_B :: EPS, PI, V

REAL_B, EXTERNAL :: ERF

!*    1. DETERMINE SHADOW FACTOR.
!     ---------------------------

EPS = 0.000001_JPRB
PI  = 4._JPRB*ATAN(_ONE_)
V   = ABS(TAN(PHI))/(SQRT(_TWO_)*SIGMA)

SHADE = _TWO_*V/( V*(_ONE_ + ERF(V)) + EXP(-V**2)/SQRT(PI) )
IF (SIGMA <= 0.01_JPRB) SHADE = _ONE_

RETURN
END FUNCTION SHADE
