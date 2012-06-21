MODULE YOMDFPB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for horizontally post-processed main fields

! NLENHFPB : Core-zone buffer length
! NELENHFP : Extension-zone buffer length
! NSTAHFPB : Start adresses of NFPROMA-sized blocks in Core-zone buffer
! NESTAHFP : Start adresses of NFPROMEL-sized blocks in Extension-zone buffer
! HFPBUF   : Core-zone buffer for
! HEFPBUF  : Extension-zone buffer for

INTEGER_M :: NLENHFPB
INTEGER_M :: NELENHFP
INTEGER_M, ALLOCATABLE :: NSTAHFPB(:)
INTEGER_M, ALLOCATABLE :: NESTAHFP(:)
REAL_B, ALLOCATABLE :: HFPBUF(:)
REAL_B, ALLOCATABLE :: HEFPBUF(:)

!     ------------------------------------------------------------------
END MODULE YOMDFPB
