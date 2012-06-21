MODULE YOMPFPB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer of horizontally post-processed physical fields

! NLENPFPBL             : length of buffer (DM-LOCAL)
! GPFPBUF(NLENPFPBL)    : buffer (DM-LOCAL)
! NSTAPFPB              : start adresses for post-processed packets
!                         of points within buffer. (DM-LOCAL)

INTEGER_M :: NLENPFPBL

REAL_B,ALLOCATABLE:: GPFPBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAPFPB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMPFPB
