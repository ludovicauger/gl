      SUBROUTINE finish_obsort(
     I     klog_io, 
     I     LD_close_logfile, LD_lib_option, LD_parallel_proc,
     O     kerror_code)
      implicit none
      integer, intent(in)  :: klog_io
      logical, intent(in)  :: LD_close_logfile
      logical, intent(in)  :: LD_lib_option, LD_parallel_proc
      integer, intent(out) :: kerror_code
      END SUBROUTINE finish_obsort
