MODULE YOMXFUB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for instantaneous diagnostics

! NLENXFUB              : length of buffer
! XFUBUF(NLENXFUB)      : buffer
! NSTAXFUB(NDGSA:NDGEN) : start adresses for packets within buffer

INTEGER_M :: NLENXFUB

REAL_B,ALLOCATABLE:: XFUBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAXFUB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMXFUB
