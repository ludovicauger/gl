MODULE YOMTIM


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Time and date of the real world (both official and computer)

! RSTART : CPU time between the start of the job and last call to the timer
! RVSTART : vector CPU time between the start of the job and last call to the
! RTIMEF : CPU time between the last two calls to the timer
! NJSTART: CPU time at start of integration

REAL_B :: RSTART
REAL_B :: RVSTART
REAL_B :: RTIMEF
INTEGER_M :: NJSTART
!     ------------------------------------------------------------------
END MODULE YOMTIM
