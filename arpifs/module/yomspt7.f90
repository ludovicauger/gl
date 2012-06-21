MODULE YOMSPT7


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays (storage of the reference)

! -   STATE VARIABLES OF THE MODEL
!      REAL SPA3T7(NFLSUR,NSEFRE,NS3D,(NSTART-NITNMI):NSTOP)
!      REAL SPA2T7(NSEFRE,NS2D,(NSTART-NITNMI):NSTOP)

REAL_B,ALLOCATABLE:: SPA3T7(:,:,:,:)
REAL_B,ALLOCATABLE:: SPA2T7(:,:,:)


! -    OF THE POINTERS


!     ------------------------------------------------------------------
END MODULE YOMSPT7
