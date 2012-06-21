MODULE YOMRFPB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer of auxilary fields (geometry,climatology) for horizontal pp

! NLENRFPBL             : length of buffer. (DM-LOCAL)
! RFPBUF(NLENRFPBL)     : buffer. (DM-LOCAL)
! NSTARFPB              : start adresses for post-processed packets
!                         of points within buffer. (DM-LOCAL)

INTEGER_M :: NLENRFPBL

REAL_B,ALLOCATABLE:: RFPBUF(:)
INTEGER_M,ALLOCATABLE:: NSTARFPB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMRFPB
