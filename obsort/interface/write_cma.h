SUBROUTINE write_cma(&
    &log_io, &
    &ddrlength, &
    &cmalength,&
    &CMA_DDRS, CMA_OUTPUT_ARRAY)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io, ddrlength, cmalength
REAL_B,    intent(in) :: CMA_DDRS(:, 0:)
REAL_B,    intent(in) :: CMA_OUTPUT_ARRAY(:)
END SUBROUTINE write_cma
