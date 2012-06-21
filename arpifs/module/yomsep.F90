MODULE YOMSEP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     USED TO IMPROVE VECTORIZATION OF SEMI-LAGRANGIAN ADJOINT

!     (=> safe vertical separation for updates)

INTEGER_M :: NVSEPC, NVSEPL
LOGICAL      LFINDVSEP


!     ------------------------------------------------------------------
END MODULE YOMSEP
