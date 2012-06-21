MODULE YOMLAP1


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    To be added to yomlap later

!  NVAINDXG       : Relationship between control space and spectral spa.
!                     and spectral state variables for transmission
!                     coefficients.
!  NSPEC2GP       : NSPEC2 PER PROCESSOR

INTEGER_M,ALLOCATABLE:: NVAINDXG(:,:)
INTEGER_M,ALLOCATABLE:: NSPEC2GP(:)

!     ------------------------------------------------------------------
END MODULE YOMLAP1
