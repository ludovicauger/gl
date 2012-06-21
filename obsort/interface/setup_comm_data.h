SUBROUTINE setup_comm_data(log_io, myproc, nproc, opponent)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io, myproc, nproc
INTEGER_M, intent(out):: opponent(:)
END SUBROUTINE setup_comm_data
