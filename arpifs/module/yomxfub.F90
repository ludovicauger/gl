MODULE YOMXFUB

USE GRIDPOINT_BUFFERS_MIX , ONLY : GRIDPOINT_BUFFER

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for instantaneous diagnostics

! XFUBUF                : buffer

TYPE(GRIDPOINT_BUFFER), POINTER :: XFUBUF => NULL()

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMXFUB
