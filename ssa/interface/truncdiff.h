SUBROUTINE TRUNCDIFF(KOUT, ptrunc, p1, p2, ptol)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT
REAL_B, intent(out)   :: ptrunc(:)
REAL_B, intent(in)    :: p1(:), p2(:)
REAL_B, intent(in)    :: ptol
END SUBROUTINE truncdiff
