MODULE YOMGPPB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for physics array

! NLENGPPB              : length of buffer
! GPPBUF(NLENGPPB)      : buffer
! NSTAGPPB(NDGSA:NDGEN) : start adresses for packets within buffer

INTEGER_M :: NLENGPPB

REAL_B,ALLOCATABLE:: GPPBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGPPB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGPPB
