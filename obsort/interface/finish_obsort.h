SUBROUTINE finish_obsort(&
    &klog_io, &
    &LD_close_logfile, LD_lib_option, LD_parallel_proc,&
    &kerror_code)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: klog_io
logical, intent(in)  :: LD_close_logfile
logical, intent(in)  :: LD_lib_option, LD_parallel_proc
INTEGER_M, intent(out) :: kerror_code
END SUBROUTINE finish_obsort
