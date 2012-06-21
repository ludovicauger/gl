MODULE YOMGP5B


#include "tsmbkind.h"

USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for physics array (trajectory)

! GP5BUF                : buffer

TYPE(gridpoint_buffer) :: GP5BUF

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMGP5B
