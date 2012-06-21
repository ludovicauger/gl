MODULE YOMGPUAB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for upper air gridpoint workfile

! NLENGUB               : length of buffer
! GPUABUF(NLENGUB)      : buffer
! NSTAGUB(NDGSA:NDGEN)  : start adresses for packets within buffer

INTEGER_M :: NLENGUB

REAL_B,ALLOCATABLE:: GPUABUF(:)
INTEGER_M,ALLOCATABLE:: NSTAGUB(:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGPUAB
