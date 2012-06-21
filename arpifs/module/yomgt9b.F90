MODULE YOMGT9B


#include "tsmbkind.h"

USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for fourier array time t-dt

! GT9BUF                : buffer

TYPE(gridpoint_buffer) :: GT9BUF

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGT9B
