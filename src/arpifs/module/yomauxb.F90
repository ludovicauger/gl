MODULE YOMAUXB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE GRIDPOINT_BUFFERS_MIX , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for unfited post-processed fields

! GAUXBUF(NLENAUXB)     : buffer

TYPE(gridpoint_buffer) :: GAUXBUF

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMAUXB
