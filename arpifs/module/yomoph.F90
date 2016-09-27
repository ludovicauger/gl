MODULE YOMOPH

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! VALHIO, VBHIO : vertical hybrid coordinate as defined in files headers


REAL(KIND=JPRB),ALLOCATABLE :: VALHIO(:)
REAL(KIND=JPRB),ALLOCATABLE :: VBHIO(:)

!     ------------------------------------------------------------------
END MODULE YOMOPH
