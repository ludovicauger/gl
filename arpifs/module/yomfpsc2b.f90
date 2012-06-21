MODULE YOMFPSC2B


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for Scan2m Full-POS subrows

! NFPINT(.,1) : Index of first active point in a post-processing subrow
! NFPINT(.,2) : Index of last active point in a post-processing subrow
! NFPSORT     : global location of output point in post-processing buffer 
! NFPSTAP     : index of the first post-processing subrow for each model packet

INTEGER_M,ALLOCATABLE:: NFPSORT(:,:)
INTEGER_M,ALLOCATABLE:: NFPSTAP(:)
INTEGER_M,ALLOCATABLE:: NFPINT(:,:)




!     ------------------------------------------------------------------
END MODULE YOMFPSC2B
