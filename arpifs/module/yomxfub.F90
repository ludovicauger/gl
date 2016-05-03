MODULE YOMXFUB

USE PARKIND1, ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for instantaneous diagnostics

! XFUBUF                : buffer

REAL (KIND=JPRB), POINTER :: XFUBUF (:,:,:) => NULL ()

!      containing pointers

!     ------------------------------------------------------------------
END MODULE YOMXFUB

