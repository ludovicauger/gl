MODULE YOMGPPB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for physics array

! GPPBUF                : buffer

TYPE(gridpoint_buffer) :: GPPBUF

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMGPPB
