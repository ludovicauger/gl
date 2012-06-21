SUBROUTINE write_cma(&
    &log_io, &
    &ddrlength, &
    &cmalength,&
    &CMA_DDRS, CMA_OUTPUT_ARRAY)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io, ddrlength, cmalength
REAL(KIND=JPRB),    intent(in) :: CMA_DDRS(:, 0:)
REAL(KIND=JPRB),    intent(in) :: CMA_OUTPUT_ARRAY(:)
END SUBROUTINE write_cma
