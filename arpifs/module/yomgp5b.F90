MODULE YOMGP5B


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for physics array (trajectory)

! NLENGP5B              : length of buffer
! GP5BUF(NLENGP5B)      : buffer
! NSTAGP5B(NDGSA:NDGEN) : start adresses for packets within buffer

INTEGER_M :: NLENGP5B

REAL_B,ALLOCATABLE:: GP5BUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGP5B(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGP5B
