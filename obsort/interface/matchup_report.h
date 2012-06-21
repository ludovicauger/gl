SUBROUTINE matchup_report(&
    &log_io, &
    &CCMA, ECMA,&
    &error_code)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
REAL_B, intent(in)    :: CCMA(:)
REAL_B, intent(inout) :: ECMA(:)
INTEGER_M, intent(out):: error_code
END SUBROUTINE matchup_report
