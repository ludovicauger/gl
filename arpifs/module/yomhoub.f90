MODULE YOMHOUB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for Hough modes

! NLENHOUB                   : length of buffer
! HOUBUF(NLENHOUB)           : buffer
! NSTAHOUB(NVMODM*(NXMAX+1)) : start adresses for packets within buffer

INTEGER_M :: NLENHOUB

REAL_B,ALLOCATABLE:: HOUBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAHOUB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMHOUB
