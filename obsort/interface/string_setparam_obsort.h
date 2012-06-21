SUBROUTINE string_setparam_obsort(&
    &log_io, symbol_name, string_value, error_code)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M,       intent(in)  :: log_io
character*(*), intent(in)  :: symbol_name
character*(*), intent(in)  :: string_value
INTEGER_M,       intent(out) :: error_code
END SUBROUTINE string_setparam_obsort
