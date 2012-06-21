MODULE YEMFFT


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Constant arrays needed by meridional FFT

REAL_B,ALLOCATABLE:: TRIGSE(:)
INTEGER_M,ALLOCATABLE:: NFAXE(:)
REAL_B,ALLOCATABLE:: TRIGSG(:,:)
INTEGER_M,ALLOCATABLE:: NFAXG(:,:)



!     POINTER STATEMENTS
!AB   POINTER (MTRIGSE,TRIGSE) , (MFAXE,NFAXE)
!     ------------------------------------------------------------------
END MODULE YEMFFT
