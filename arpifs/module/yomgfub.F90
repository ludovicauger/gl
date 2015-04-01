MODULE YOMGFUB

USE GRIDPOINT_BUFFERS_MIX , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for cumulative diagnostics

! GFUBUF                : buffer

TYPE(gridpoint_buffer), POINTER :: GFUBUF => NULL()

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMGFUB
