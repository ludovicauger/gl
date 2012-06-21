SUBROUTINE real_collect(log_io,&
    &v, dim1_v, len_v, &
    &k_vstart, local_len_v,&
    &pseudo_root)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io, pseudo_root
INTEGER_M, intent(in)    :: dim1_v, len_v, k_vstart
INTEGER_M, intent(inout) :: local_len_v
REAL_B,    intent(inout) :: v(dim1_v, len_v)
END SUBROUTINE real_collect
