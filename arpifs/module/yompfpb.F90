MODULE YOMPFPB

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Buffer for horizontally post-processed auxilary surface fields

REAL(KIND=JPRB), ALLOCATABLE :: GFPBUF(:,:,:)

!     ------------------------------------------------------------------
END MODULE YOMPFPB
