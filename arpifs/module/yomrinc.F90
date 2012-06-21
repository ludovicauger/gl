MODULE YOMRINC

#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! NTLMAX  : TRUNCATION OF THE INPUT CONTROL VECTOR (MULTI-INCREMENTAL)
! NTLEFRE : (NTLMAX+1)*(NTLMAX+1)
! NTLPEC2G: (NTLMAX+1)*(NTLMAX+2)
! QNLMINQ : minimum Q returned by QNEGLIM (and TOVCLR)
! QNLCURV : controls curvature of QNEGLIM transfer function for small Q

! SPA3I   : array to hold increment
! SPA2I   : array to hold increment

!     ------------------------------------------------------------------

REAL_B,ALLOCATABLE:: SPA3I(:,:,:)
REAL_B,ALLOCATABLE:: SPA2I(:,:)

REAL_B :: QNLMINQ
REAL_B :: QNLCURV

END MODULE YOMRINC
