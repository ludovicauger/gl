MODULE YOMSPHB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for Hough modes

! NLENSPHB                   : length of buffer
! SPHBUF(NLENSPHB)           : buffer
! NSTASPHB(NVMODM*(NXMAX+1)) : start adresses for packets within buffer

INTEGER_M :: NLENSPHB

REAL_B,ALLOCATABLE:: SPHBUF(:)
INTEGER_M,ALLOCATABLE:: NSTASPHB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMSPHB
