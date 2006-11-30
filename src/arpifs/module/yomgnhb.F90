MODULE YOMGNHB

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for gridpoint workfile needed in non hydrostatic dynamics

! GPNHBUF  : buffer

TYPE(gridpoint_buffer) :: GPNHBUF

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMGNHB
