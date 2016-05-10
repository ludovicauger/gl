MODULE YOMGFUB

USE PARKIND1, ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for cumulative diagnostics

! GFUBUF                : buffer

REAL (KIND=JPRB), POINTER :: GFUBUF (:,:,:)

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMGFUB

