MODULE YOMDIF


#include "tsmbkind.h"

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------

! CFIELD : name of field
! CXREF  : prefixe of field
! NNIVO  : level of field
! NRETGP : 1 if return in grid point space

INTEGER_M, PARAMETER :: JPMAXFI=300
CHARACTER*16 CFIELD(JPMAXFI)
CHARACTER*8 CXREF(JPMAXFI)
INTEGER_M :: NNIVO(JPMAXFI)
INTEGER_M :: NRETGP

!     ------------------------------------------------------------------
END MODULE YOMDIF
