MODULE YOMTEND


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ----------------------------------------------------------------

!*    Diabatic tendencies in grid point space (Distributed memory)

!    GTENDU     : Accumulated grid point tendencies for wind U
!    GTENDV     : Accumulated grid point tendencies for wind V
!    GTENDT     : Accumulated grid point tendencies for temperature T
!    GTNDPS     : Accumulated grid point tendencies for pressure PS
!    NTNDPNT    : Pointer to start of the NPROMA grid points being
!                 updated among the NGPTOT grid points on the processor.

REAL_B,ALLOCATABLE:: GTENDU(:,:)
REAL_B,ALLOCATABLE:: GTENDV(:,:)
REAL_B,ALLOCATABLE:: GTENDT(:,:)
REAL_B,ALLOCATABLE:: GTNDPS(:)

INTEGER_M :: NTNDPNT
END MODULE YOMTEND
