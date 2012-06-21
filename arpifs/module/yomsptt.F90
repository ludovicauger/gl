MODULE YOMSPTT


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays : tendencies in case of stretching


! -   ARRAYS

REAL_B,ALLOCATABLE:: SPTVOR(:,:)
REAL_B,ALLOCATABLE:: SPTDIV(:,:)
REAL_B,ALLOCATABLE:: SPTT(:,:)
REAL_B,ALLOCATABLE:: SPTSP(:)

! -   


!     ------------------------------------------------------------------
END MODULE YOMSPTT
