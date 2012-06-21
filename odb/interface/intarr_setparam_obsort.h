SUBROUTINE intarr_setparam_obsort(&
    &log_io, symbol_name, &
    &intarr_value, arrlen,&
    &error_code)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M,       intent(in)  :: log_io
character*(*), intent(in)  :: symbol_name
INTEGER_M,       intent(in)  :: arrlen
INTEGER_M,       intent(in)  :: intarr_value(arrlen)
INTEGER_M,       intent(out) :: error_code
END SUBROUTINE intarr_setparam_obsort
