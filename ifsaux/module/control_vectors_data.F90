MODULE CONTROL_VECTORS_DATA

#include "tsmbkind.h"

IMPLICIT NONE
SAVE

INTEGER_M :: nsmax, nmsmax, nserr, nobtov, nobtovg, nvatovv, nflevl, nflevg, &
           & mytovoff, nctl3, nctl2, nctl1, nparam
INTEGER_M, ALLOCATABLE :: ngrb3(:), ngrb2(:), mylevs(:)
LOGICAL :: ltovscv, lmoderr, lelam

END MODULE CONTROL_VECTORS_DATA
