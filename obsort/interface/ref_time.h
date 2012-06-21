SUBROUTINE ref_time(iodate, iotime, reftime)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: iodate ! Date in format YYYYMMDD
INTEGER_M, intent(in)  :: iotime ! Time in format HHMMSS
INTEGER_M, intent(out) :: &
    &reftime              ! Reference time since NREFYYYYMMDD in minutes
END SUBROUTINE ref_time
