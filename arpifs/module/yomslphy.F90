MODULE YOMSLPHY


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
! LSLPHY : .TRUE. if SEMILAGRANGIAN-PHYSICS ON.
! RSLWX  : Level of implicitness for SEMILAGRANGIAN-PHYSICS.

REAL_B   , PARAMETER :: RSLWX=_HALF_

LOGICAL LSLPHY

INTEGER_M :: NVTEND

REAL_B,ALLOCATABLE :: SAVTEND(:,:,:,:)

END MODULE YOMSLPHY
