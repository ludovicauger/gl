MODULE YOMCT3


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the model  (changed at level 3)

! NSTEP   : current timestep of model
! NSPLI   : current level of splitting
! LGPQINSP: .TRUE. if grid-point Q initialized from spectral field

INTEGER_M :: NSTEP
INTEGER_M :: NSPLI
LOGICAL LGPQINSP

!     ------------------------------------------------------------------
END MODULE YOMCT3
