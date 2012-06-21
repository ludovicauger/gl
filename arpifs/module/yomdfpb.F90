MODULE YOMDFPB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for fully-post-processed dynamic fields

! NLENDFPBL             : length of buffer. (DM-LOCAL)
! GDFPBUF(NLENDFPBL)    : buffer. (DM-LOCAL)
! NSTADFPB              : start adresses for post-processed packets
!                         of points within buffer. (DM-LOCAL)

INTEGER_M :: NLENDFPBL

REAL_B,ALLOCATABLE:: GDFPBUF(:)
INTEGER_M,ALLOCATABLE:: NSTADFPB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMDFPB
