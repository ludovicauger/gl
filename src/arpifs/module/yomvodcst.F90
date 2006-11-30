MODULE YOMVODCST

USE PARKIND1  ,ONLY : JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE:: CSTVO(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: CSTDIV(:,:)

!     ------------------------------------------------------------------
END MODULE YOMVODCST
