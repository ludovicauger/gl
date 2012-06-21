MODULE YOMGT9B


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time t-dt

! NLENGT9B              : length of buffer
! GT9BUF(NLENGT9B)      : buffer
! NSTAGT9B(NDGSA:NDGEN) : start adresses for packets within buffer

INTEGER_M :: NLENGT9B

REAL_B,ALLOCATABLE:: GT9BUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGT9B(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGT9B
