MODULE YOMAUXB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for unfited post-processed fields

! NLENAUXB              : length of buffer
! GAUXBUF(NLENAUXB)     : buffer
! NSTAAUXB(NDGSA:NDGEN) : start adresses for packets within buffer

INTEGER_M :: NLENAUXB

REAL_B,ALLOCATABLE:: GAUXBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAAUXB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMAUXB
