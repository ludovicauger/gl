MODULE YOMCT2


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for the model - changed at level 2 during ex.

! NSTAR2  : first timestep of model
! NSTOP2  : last timestep of model
! NSTP    : length of an elementary covariance transport (Kalman filter)

INTEGER_M :: NSTAR2
INTEGER_M :: NSTOP2
INTEGER_M :: NSTP

!     ------------------------------------------------------------------
END MODULE YOMCT2
