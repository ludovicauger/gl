SUBROUTINE vmatchup(&
    &log_io, info, retcode,&
    &CMAFILE_IN, CMAFILE_OUT)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(out) :: info(:), retcode
character(len=*), intent(in)   , optional :: cmafile_in(:)
character(len=*), intent(inout), optional :: cmafile_out
END SUBROUTINE vmatchup
