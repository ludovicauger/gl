MODULE YOMCOSJB


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Cost function management of first guess constraint
!*    (for data assimilation)

! FJBCOST  :  VALUE OF THE COST-FUNCTION

!     REAL FJBCOST(NF3D+NFD2D+NVATOVV,NUMP)

REAL_B,ALLOCATABLE:: FJBCOST(:,:)

!     ------------------------------------------------------------------
END MODULE YOMCOSJB
