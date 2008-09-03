MODULE YOMGFUB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE GRIDPOINT_BUFFERS_MIX , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for cumulative diagnostics

! GFUBUF                : buffer

TYPE(gridpoint_buffer) :: GFUBUF

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMGFUB
