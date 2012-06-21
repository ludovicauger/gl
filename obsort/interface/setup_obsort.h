      SUBROUTINE setup_obsort(
     I     LD_open_logfile, LD_lib_option, LD_parallel_proc,
     B     klog_io, CD_logfile,
     B     kprocA, kprocB,
     O     kmyproc, kproc, kcommunicator,
     O     kerror_code)
      implicit none
      logical, intent(in)    :: LD_open_logfile
      logical, intent(in)    :: LD_lib_option, LD_parallel_proc
      integer, intent(inout) :: kprocA, kprocB, klog_io
      character*(*), intent(inout) :: CD_logfile
      integer, intent(inout) :: kmyproc, kproc
      integer, intent(out)   :: kcommunicator
      integer, intent(out)   :: kerror_code
      END SUBROUTINE setup_obsort
