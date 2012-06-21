MODULE YOMGPUAB


#include "tsmbkind.h"

USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for upper air gridpoint workfile

! GPUABUF               : buffer

TYPE(gridpoint_buffer) :: GPUABUF

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGPUAB
