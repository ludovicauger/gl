MODULE YOMRFPB

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for climatology & geometry fields in post processing geometry

REAL(KIND=JPRB), ALLOCATABLE :: RFPBUF(:,:,:)

!     ------------------------------------------------------------------

END MODULE YOMRFPB
