MODULE YEMFPG


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------


!*    Auxilary arrays needed exclusively for fullpos Aladin

! NFPLOC : location of the bogussed points within the gaussian grid 
!          while post-processing from aladin to arpege

INTEGER_M,ALLOCATABLE:: NFPLOC(:)

!     ------------------------------------------------------------------
END MODULE YEMFPG
