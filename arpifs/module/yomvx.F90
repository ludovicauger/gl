MODULE YOMVX


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     SPECTRAL "ENHANCED DIFFUSION" ARRAYS

!     NVXTSK              : dimension for VMOXM.
!     VMAX(NFLEVG)        : MAXIMUM ((a/rs) * REAL WIND * MAP FACTOR)
!                           FOR EACH LEVEL.
!     VMOXM(NFLEVG,NVXTSK): MAXIMUM ((a/rs) * REAL WIND * MAP FACTOR)
!                           FOR EACH LEVEL AND EACH TASK.
!     VCFL(NFLEVG)        : MAXIMUM CFL NUMBER IN THE VERTICAL.
!     VMAXBELOW(NFLEVG)   : vmax for LFREIN

INTEGER_M :: NVXTSK

REAL_B,ALLOCATABLE:: VMAX(:)
REAL_B,ALLOCATABLE:: VCFL(:)
REAL_B,ALLOCATABLE:: VMOXM(:,:)
REAL_B,ALLOCATABLE:: VMAXBELOW(:)

!     ------------------------------------------------------------------
END MODULE YOMVX
