MODULE YOMSLPHY


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
! LSLPHY : .TRUE. if SEMILAGRANGIAN-PHYSICS ON.
! RSLWX  : Level of implicitness for SEMILAGRANGIAN-PHYSICS.

REAL_B   , PARAMETER :: RSLWX=_HALF_

LOGICAL LSLPHY

END MODULE YOMSLPHY
