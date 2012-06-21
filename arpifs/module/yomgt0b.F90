MODULE YOMGT0B


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! GPDEPART : Gridpoint departures (used to run 4dVar without the model in
!            the truncated Newton minimization scheme).

REAL_B,ALLOCATABLE:: GPDEPART(:,:,:)

!     ------------------------------------------------------------------
END MODULE YOMGT0B
