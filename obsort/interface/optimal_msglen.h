SUBROUTINE optimal_msglen(log_io, &
    &MAX_MSGLEN, proposed_len,&
    &old_len)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io, proposed_len
INTEGER_M, intent(inout) :: MAX_MSGLEN
INTEGER_M, intent(out)   :: old_len
END SUBROUTINE optimal_msglen
