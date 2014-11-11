MODULE YOMPFPB

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for horizontally post-processed auxilary surface fields

REAL(KIND=JPRB), ALLOCATABLE, TARGET  :: GFPBUF_DEP(:,:,:)
REAL(KIND=JPRB), POINTER              :: GFPBUF(:,:,:)

!     ------------------------------------------------------------------
END MODULE YOMPFPB
