MODULE YEMFPSP

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays, FULLPOS

! -   MEAN VALUES OF THE WIND COMPONENTS

REAL(KIND=JPRB),ALLOCATABLE:: SPUFP(:)
REAL(KIND=JPRB),ALLOCATABLE:: SPVFP(:)

! -   POINTERS

! pruned !!

!     ------------------------------------------------------------------
END MODULE YEMFPSP
