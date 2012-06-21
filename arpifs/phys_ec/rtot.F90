FUNCTION RTOT(THETA)

!***  DETERMINE FRESNEL REFLECTION COEFFICIENTS


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     THETA          REAL         INCIDENCE ANGLE

!----------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: THETA

REAL_B :: RTOT

!     LOCAL REAL SCALARS
REAL_B :: C, R, R2, RPARR, RPERP, S, SQ


!*    1.0  DETERMINE FRESNEL REFLECTION COEFFICIENTS
!          -----------------------------------------

R  = 1.334_JPRB
R2 = R**2

S = SIN(THETA)
C = COS(THETA)

SQ = SQRT(R2-S**2)

RPERP = ( (SQ-R2*C)/(SQ+R2*C) )**2
RPARR = ( (SQ-C)/(SQ+C) )**2

RTOT = _HALF_*(RPERP+RPARR)

RETURN
END FUNCTION RTOT
