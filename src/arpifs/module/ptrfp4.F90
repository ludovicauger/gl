MODULE PTRFP4

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE TYPE_FPRQPHYS, ONLY : TYPE_FPRQPHY

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for post-processing of physical files

!     YRQGFP   : current request description for calculation

TYPE(TYPE_FPRQPHY) :: YRQGFP

!     ------------------------------------------------------------------
END MODULE PTRFP4
