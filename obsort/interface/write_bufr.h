SUBROUTINE write_bufr(log_io, bufrlength, BUFR_OUTPUT_ARRAY)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io, bufrlength
INTEGER_M, intent(in) :: BUFR_OUTPUT_ARRAY(:)
END SUBROUTINE write_bufr
