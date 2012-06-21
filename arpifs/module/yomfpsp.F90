MODULE YOMFPSP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Full-POS spectral array
!     SPBFP : Spectral coefficients for each field
!     UMEAN : Mean wind - first component (for LAM)
!     VMEAN : Mean wind - second component (for LAM)

REAL_B,ALLOCATABLE :: SPBFP(:,:)
REAL_B,ALLOCATABLE :: UMEAN(:)
REAL_B,ALLOCATABLE :: VMEAN(:)

!     ------------------------------------------------------------------
END MODULE YOMFPSP
