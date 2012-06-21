SUBROUTINE setup_obsort(&
    &LD_open_logfile, LD_lib_option, LD_parallel_proc,&
    &klog_io, CD_logfile,&
    &kprocA, kprocB,&
    &kmyproc, kproc, kcommunicator,&
    &kerror_code)

#include "tsmbkind.h"

IMPLICIT NONE

logical, intent(in)    :: LD_open_logfile
logical, intent(in)    :: LD_lib_option, LD_parallel_proc
INTEGER_M, intent(inout) :: kprocA, kprocB, klog_io
character*(*), intent(inout) :: CD_logfile
INTEGER_M, intent(inout) :: kmyproc, kproc
INTEGER_M, intent(out)   :: kcommunicator
INTEGER_M, intent(out)   :: kerror_code
END SUBROUTINE setup_obsort
