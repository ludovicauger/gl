MODULE YOMVX


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!     SPECTRAL "BRAKE" ARRAYS

!     VMAX(NFLEV)         : MAXIMUM (REAL WIND * MAP FACTOR) FOR EACH LEVEL
!     VMOXM(NFLEV,NVXTSK) : MAXIMUM (REAL WIND * MAP FACTOR)
!                           FOR EACH LEVEL AND EACH TASK
!     VCFL(NFLEV)         : MAXIMUM CFL NUMBER IN THE VERTICAL

INTEGER_M :: NVXTSK

REAL_B,ALLOCATABLE:: VMAX(:)
REAL_B,ALLOCATABLE:: VCFL(:)
REAL_B,ALLOCATABLE:: VMOXM(:,:)

!      containing pointers


!     ------------------------------------------------------------------
END MODULE YOMVX
