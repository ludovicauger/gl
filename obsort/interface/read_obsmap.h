SUBROUTINE read_obsmap(&
    &log_io, retcode,&
    &obs)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)              :: log_io
INTEGER_M, intent(out)             :: retcode
INTEGER_M, intent(inout), optional :: obs(:,:)
END SUBROUTINE read_obsmap
