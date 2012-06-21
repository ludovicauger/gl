MODULE YOMVPOS


#include "tsmbkind.h"

USE TYPE_FPRQDYNS, ONLY : TYPE_FPRQDYN

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for post-processing of dynamic files

!     XFPLEV    : values of post-processing levels for the current scan
!     NXFPLEV   : number of post-processing levels for the current scan
!     QFPTYPE   : current request description for calculation
!     NFPOSDYN  : number of requested fields for the current scan
!     NFPTRDYN  : internal codes of the requested fields for the current scan
!     MYSFSET   : Index of my spectral fields set

INTEGER_M :: NXFPLEV
INTEGER_M :: NFPOSDYN
INTEGER_M :: MYSFSET

INTEGER_M, ALLOCATABLE :: NFPTRDYN(:)
REAL_B, ALLOCATABLE:: XFPLEV(:)

TYPE(TYPE_FPRQDYN) :: QFPTYPE


!     ------------------------------------------------------------------
END MODULE YOMVPOS
