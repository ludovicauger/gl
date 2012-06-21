MODULE YOMPFPB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for horizontally post-processed auxilary surface fields

! NLENGFPB : Core-zone buffer length
! NELENGFP : Extension-zone buffer length
! NSTAGFPB : Start adresses of NFPROMA-sized blocks in Core-zone buffer
! NESTAGFP : Start adresses of NFPROMEL-sized blocks in Extension-zone buffer
! GFPBUF   : Core-zone buffer for
! GEFPBUF  : Extension-zone buffer for

INTEGER_M :: NLENGFPB
INTEGER_M :: NELENGFP
INTEGER_M, ALLOCATABLE :: NSTAGFPB(:)
INTEGER_M, ALLOCATABLE :: NESTAGFP(:)
REAL_B, ALLOCATABLE :: GFPBUF(:)
REAL_B, ALLOCATABLE :: GEFPBUF(:)

!     ------------------------------------------------------------------
END MODULE YOMPFPB
