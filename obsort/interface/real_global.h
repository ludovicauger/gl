SUBROUTINE real_global(&
    &operation, log_io, &
    &v, len_v,&
    &pseudo_root)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M,       intent(in)     :: log_io, len_v
character*(*), intent(in)     :: operation
REAL_B,          intent(inout)  :: v(len_v)
INTEGER_M,       intent(in)     :: pseudo_root
END SUBROUTINE real_global
