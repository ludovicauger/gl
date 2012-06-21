MODULE YOMFPSC2

!    Control variables for horizontal post-processing

! NFPSORT  : Location of points in post-processing buffer
! NFPSTART : Start index of points in a working array
! NFPEND   : End index of points in a working array
! NFPROMA  : Size of working arrays for horizontal post-processing
! NFPBLOCS : Number of NFPROMA-sized blocs


#include "tsmbkind.h"

IMPLICIT NONE

SAVE


INTEGER_M,ALLOCATABLE :: NFPSORT(:,:)
INTEGER_M,ALLOCATABLE :: NFPSTART(:)
INTEGER_M,ALLOCATABLE :: NFPEND(:)

INTEGER_M :: NFPROMA
INTEGER_M :: NFPBLOCS

!     ------------------------------------------------------------------

END MODULE YOMFPSC2
