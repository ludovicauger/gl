MODULE YOMRINC


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! NTLMAX  : TRUNCATION OF THE VARIATIONAL JOB
! NTLEFRE : (NTLMAX+1)*(NTLMAX+1)
! NTLPEC2G: (NTLMAX+1)*(NTLMAX+2)
! NTLPLEN : LENGTH OF THE PHYSICAL ARRAYS.
! LNEGHYP : .T. WE constrain Q to be between 0. and 1.1 Qsat
! QNLMINQ : minimum Q returned by QNEGLIM (and TOVCLR)
! QNLCURV : controls curvature of QNEGLIM transfer function for small Q
! LO3FILT : .T. We use O3NEGLIM transfer function
! O3NLMINO3: minimum O3 returned by O3NEGLIM (and TOVCLR)
! O3NLCURV: controls curvature of O3NEGLIM transfer function for small O3

! SPA3I   : array to hold increment
! SPA2I   : array to hold increment

!     ------------------------------------------------------------------

INTEGER_M :: NTLMAX
INTEGER_M :: NTLEFRE
INTEGER_M :: NTLPEC2G
INTEGER_M :: NTLPLEN

REAL_B,ALLOCATABLE:: SPA3I(:,:,:)
REAL_B,ALLOCATABLE:: SPA2I(:,:)

LOGICAL LNEGHYP
LOGICAL LO3FILT
REAL_B :: QNLMINQ
REAL_B :: QNLCURV
REAL_B :: O3NLMINO3
REAL_B :: O3NLCURV


END MODULE YOMRINC
