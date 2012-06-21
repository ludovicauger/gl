SUBROUTINE precheck(log_io, &
    &DDR_IN, BUFR_IN)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
REAL_B,    intent(in), OPTIONAL :: DDR_IN(:)
INTEGER_M, intent(in), OPTIONAL :: BUFR_IN(:)
END SUBROUTINE precheck
