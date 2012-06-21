MODULE YEMGNHB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for gridpoint workfile needed in non hydrostatic dynamics

! NLENGNB  : length of buffer
! GPNHBUF  : buffer
! NSTAGNB  : start adresses for packets within buffer

INTEGER_M :: NLENGNB

REAL_B,ALLOCATABLE:: GPNHBUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGNB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YEMGNHB
