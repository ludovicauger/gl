MODULE YOMGFUB

USE GRIDPOINT_BUFFERS_MIX , ONLY : GRIDPOINT_BUFFER

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for cumulative diagnostics

! GFUBUF                : buffer

TYPE(GRIDPOINT_BUFFER), POINTER :: GFUBUF => NULL()

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMGFUB
