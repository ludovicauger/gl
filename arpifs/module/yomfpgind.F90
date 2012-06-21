MODULE YOMFPGIND

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM),ALLOCATABLE:: NFPRGPNUM(:)
INTEGER(KIND=JPIM),ALLOCATABLE:: NFPRGPIND(:,:)

!     ------------------------------------------------------------------      
END MODULE YOMFPGIND
