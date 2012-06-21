SUBROUTINE int_setparam_obsort(&
    &log_io, symbol_name, int_value, error_code)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M,       intent(in)  :: log_io
character*(*), intent(in)  :: symbol_name
INTEGER_M,       intent(in)  :: int_value
INTEGER_M,       intent(out) :: error_code
END SUBROUTINE int_setparam_obsort
