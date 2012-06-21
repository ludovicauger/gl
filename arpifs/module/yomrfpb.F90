MODULE YOMRFPB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for climatology & geometry fields in post processing geometry

! NLENRFPB : Core-zone buffer length
! NELENRFP : Extension-zone buffer length
! NSTARFPB : Start adresses of NFPROMA-sized blocks in Core-zone buffer
! NESTARFP : Start adresses of NFPROMEL-sized blocks in Extension-zone buffer
! RFPBUF   : Core-zone buffer for
! REFPBUF  : Extension-zone buffer for

INTEGER_M :: NLENRFPB
INTEGER_M :: NELENRFP
INTEGER_M, ALLOCATABLE :: NSTARFPB(:)
INTEGER_M, ALLOCATABLE :: NESTARFP(:)
REAL_B, ALLOCATABLE :: RFPBUF(:)
REAL_B, ALLOCATABLE :: REFPBUF(:)

!     ------------------------------------------------------------------

END MODULE YOMRFPB
