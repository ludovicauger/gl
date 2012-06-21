MODULE YOMVPOS


#include "tsmbkind.h"

USE FULLPOS_TYPES, ONLY : fullpos_request

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Control variables for post-processing of dynamic files

!     XFPLEV    : values of post-processing levels for the current scan
!     NXFPLEV   : number of post-processing levels for the current scan
!     QFPTYPE   : current request description for calculation
!     NFPOSDYN  : number of requested fields for the current scan
!     NFPTRDYN  : internal codes of the requested fields for the current scan

INTEGER_M :: NXFPLEV
INTEGER_M :: NFPOSDYN

INTEGER_M, ALLOCATABLE :: NFPTRDYN(:)
REAL_B, ALLOCATABLE:: XFPLEV(:)

TYPE(fullpos_request) :: QFPTYPE

!     ------------------------------------------------------------------
END MODULE YOMVPOS
