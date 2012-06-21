MODULE YOMGFUB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for cumulative diagnostics

! NLENGFUB              : length of buffer
! GFUBUF(NLENGFUB)      : buffer
! NSTAGFUB(NDGSA:NDGEN) : start adresses for packets within buffer

INTEGER_M :: NLENGFUB

REAL_B,ALLOCATABLE:: GFUBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGFUB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGFUB
