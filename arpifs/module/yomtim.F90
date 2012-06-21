MODULE YOMTIM


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Time and date of the real world (both official and computer)

! RSTART : CPU time between the start of the job and last call to the timer
! RVSTART : vector CPU time between the start of the job and last call to the
! RTIMEF : wallclock time between the last two calls to the timer

REAL_B :: RSTART
REAL_B :: RVSTART
REAL_B :: RTIMEF

!     ------------------------------------------------------------------
END MODULE YOMTIM
