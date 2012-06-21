FUNCTION ERF(V)

!***  DETERMINE ERROR FUNCTION


!     VARIABLE       TYPE         PURPOSE
!     --------       ----         -------

!     V              REAL         SHADE PARAMETER

!----------------------------------------------------------------------


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY REAL SCALARS
REAL_B :: V

REAL_B :: ERF

!     LOCAL REAL SCALARS
REAL_B :: A1, A2, A3, P, Z


!*    1. DETERMINE SHADOW FACTOR.
!     ---------------------------

P  = .47047_JPRB
A1 = .3480242_JPRB
A2 = -.0958798_JPRB
A3 = .7478556_JPRB

Z = _ONE_/(_ONE_+P*V)

ERF = _ONE_ -(A1*Z+A2*Z**2+A3*Z**3)*EXP(-V**2)

RETURN
END FUNCTION ERF
