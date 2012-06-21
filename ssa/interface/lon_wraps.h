SUBROUTINE lon_wraps(pfield, koverlap)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B, intent(inout) :: pfield(:)
INTEGER_M, intent(in) :: koverlap
END SUBROUTINE lon_wraps
