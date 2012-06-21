SUBROUTINE update_ddr(&
    &log_io, &
    &update_timeslot_section,&
    &ddrlength, &
    &cmalength, cmanobs,&
    &CMA_DDRS, CMA_ARRAY,&
    &mype)

#include "tsmbkind.h"

IMPLICIT NONE

logical, intent(in) :: update_timeslot_section
INTEGER_M, intent(in) :: log_io, ddrlength, cmalength, cmanobs
REAL_B,    intent(inout) :: CMA_DDRS(:, 0:)
REAL_B,    intent(in) :: CMA_ARRAY(:)
INTEGER_M, intent(in) :: mype
END SUBROUTINE update_ddr
