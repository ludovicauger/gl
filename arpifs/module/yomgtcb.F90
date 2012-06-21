MODULE YOMGTCB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array corresponding to transmission coefficients. 

! NLENGTCB              : length of buffer
! GTCBUF(NLENGTCB)      : buffer
! NSTAGTCB(NDGSA:NDGEN) : start adresses for latitudes within buffer

INTEGER_M :: NLENGTCB

REAL_B,ALLOCATABLE:: GTCBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGTCB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGTCB
