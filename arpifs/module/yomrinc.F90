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
! LIORINC : .T. => increment saved in file

! SPA3I   : array to hold increment in the case LIORINC=.F.
! SPA2I   : array to hold increment in the case LIORINC=.F.

!     ------------------------------------------------------------------

INTEGER_M :: NTLMAX
INTEGER_M :: NTLEFRE
INTEGER_M :: NTLPEC2G
INTEGER_M :: NTLPLEN

REAL_B,ALLOCATABLE:: SPA3I(:,:,:)
REAL_B,ALLOCATABLE:: SPA2I(:,:)

LOGICAL LNEGHYP
LOGICAL LIORINC
REAL_B :: QNLMINQ
REAL_B :: QNLCURV


END MODULE YOMRINC
