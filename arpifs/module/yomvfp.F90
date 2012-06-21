MODULE YOMVFP


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

!*    Switches for using FullPos in the incremental.
! LSPINT  : .T. the low resolution fg and analyses will be directly read into
!               the high resolution run and padded with zeros (ECMWF only)

LOGICAL LSPINT

!     ------------------------------------------------------------------
END MODULE YOMVFP
