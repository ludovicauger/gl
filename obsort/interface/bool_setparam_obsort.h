SUBROUTINE bool_setparam_obsort(&
    &log_io, symbol_name, boolean_value, error_code)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M,       intent(in)  :: log_io
character*(*), intent(in)  :: symbol_name
logical,       intent(in)  :: boolean_value
INTEGER_M,       intent(out) :: error_code
END SUBROUTINE bool_setparam_obsort
