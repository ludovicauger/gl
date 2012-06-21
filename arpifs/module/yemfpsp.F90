MODULE YEMFPSP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays, FULLPOS

! -   MEAN VALUES OF THE WIND COMPONENTS

REAL_B,ALLOCATABLE:: SPUFP(:)
REAL_B,ALLOCATABLE:: SPVFP(:)

! -   

!LD      /PEMFPSP/ SFPSPU ,SFPSPV

! -   POINTERS

!AB   POINTER (MFPSPU ,SPUFP ),(MFPSPV,SPVFP)

!     ------------------------------------------------------------------
END MODULE YEMFPSP
