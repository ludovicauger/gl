MODULE YEMSPT


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays (storage of the trajectory)

! -   MEAN VALUES OF THE WIND COMPONENTS

!C
!C      REAL SPA1T(NFLEV,2,(NSTART-NITNMI):NSTOP,NTSPL)
!C
REAL_B,ALLOCATABLE:: SPA1T(:,:,:,:)
!C
!C     OF POINTERS
!C


!     ------------------------------------------------------------------
END MODULE YEMSPT
