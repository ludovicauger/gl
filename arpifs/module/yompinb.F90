MODULE YOMPINB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time t-dt

! RPINBUF(NLENPINB)    : buffer
! NSTAPINB(5+2*NVMODM) : start adresses for packets within buffer

REAL_B,ALLOCATABLE:: RPINBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAPINB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMPINB
