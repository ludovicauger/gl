MODULE YOMDFPB

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for horizontally post-processed main fields

REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: HFPBUF_DEP(:,:,:)
REAL(KIND=JPRB), POINTER              :: HFPBUF(:,:,:)

!     ------------------------------------------------------------------
END MODULE YOMDFPB
