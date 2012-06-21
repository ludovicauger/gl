SUBROUTINE update_ddr(&
    &log_io, &
    &update_timeslot_section,&
    &ddrlength, &
    &cmalength, cmanobs,&
    &CMA_DDRS, CMA_ARRAY,&
    &mype)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

logical, intent(in) :: update_timeslot_section
INTEGER(KIND=JPIM), intent(in) :: log_io, ddrlength, cmalength, cmanobs
REAL(KIND=JPRB),    intent(inout) :: CMA_DDRS(:, 0:)
REAL(KIND=JPRB),    intent(in) :: CMA_ARRAY(:)
INTEGER(KIND=JPIM), intent(in) :: mype
END SUBROUTINE update_ddr
