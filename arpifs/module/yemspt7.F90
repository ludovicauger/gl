MODULE YEMSPT7


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Spectral arrays (storage of the reference)

! -   MEAN VALUES OF THE WIND COMPONENTS

!C
!C      REAL SPA1T7(NFLEVG,2,(NSTART-NITNMI):NSTOP)
!C
REAL_B,ALLOCATABLE:: SPA1T7(:,:,:)
!C
!C     OF POINTERS
!C


!     ------------------------------------------------------------------
END MODULE YEMSPT7
