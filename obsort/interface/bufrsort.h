SUBROUTINE bufrsort(log_io, info, retcode,&
    &bufr_in,  bufrfile_in,&
    &bufr_out, bufrfile_out)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(out) :: info(:), retcode
INTEGER_M,       intent(inout), optional, TARGET  :: bufr_in(:)
character*(*), intent(in),    optional  :: bufrfile_in(:)
INTEGER_M,       intent(out),    optional, TARGET :: bufr_out(:)
character*(*), intent(inout),  optional :: bufrfile_out
END SUBROUTINE bufrsort
