MODULE PTRFPB2


#include "tsmbkind.h"

USE PARFPOS, ONLY : JPOSPHY


IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Auxilary surface grid point fields used for pre - post-processing

!     MAFPTR : Field pointers (fixed dimension)
!     MFPVT0 : internal codes of auxilary surface grid point fields
!     NFPVT0 : Number of Auxilary 'surface' grid point fields

INTEGER_M :: MAFPTR(JPOSPHY)

INTEGER_M, ALLOCATABLE :: MFPVT0(:)

INTEGER_M :: NFPVT0

!     ------------------------------------------------------------------
END MODULE PTRFPB2
