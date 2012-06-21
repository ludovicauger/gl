FUNCTION PDSL(S,SIGMA)

!***  DETERMINE PROBABILITY DISTRIBUTION OF SLOPES

!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     S              REAL         SLOPE
!     SIGMA          REAL         RMS SLOPE

!----------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: S
REAL_B :: SIGMA

REAL_B :: PDSL

!     LOCAL REAL SCALARS
REAL_B :: PI


!*    1.0  DETERMINE PROBABILITY DISTRIBUTION.
!          -----------------------------------

PI = 4._JPRB*ATAN(_ONE_)
PDSL  = _ONE_/(SIGMA*SQRT(_TWO_*PI))*EXP(-_HALF_*(S/SIGMA)**2)

RETURN
END FUNCTION PDSL
