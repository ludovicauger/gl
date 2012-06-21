      SUBROUTINE finish_obsort(
     I     klog_io, 
     I     LD_close_logfile, LD_lib_option, LD_parallel_proc,
     O     kerror_code)


      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMSTDIN , ONLY : NULOUT, use_newcmaio

      implicit none

      integer, intent(in)  :: klog_io
      logical, intent(in)  :: LD_close_logfile
      logical, intent(in)  :: LD_lib_option, LD_parallel_proc
      integer, intent(out) :: kerror_code

! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "memory_usage.h"
#include "freemem_obsort.h"
      END INTERFACE

      integer iret
      integer t1, t2, iusrcl
      common/yom_obsort_timer/ t1, t2
      external iusrcl
      double precision timediff
      timediff(t1,t2) = dble(t2-t1)/1000.0D0

c-----------------------------------------------------------------------
c**   Print a sort of banner

      write(klog_io,'(//,10x,a,//)') '*** FINISH_OBSORT ***'

      kerror_code = 0

      if (use_newcmaio) call cma_wrapup(iret)

c-----------------------------------------------------------------------

      if (LD_parallel_proc) then
         if (.not. LD_lib_option) then
c-----------------------------------------------------------------------
c**   Wait until all processors have reached this place

            call mpe_barrier(iret)

         endif
      endif

c-----------------------------------------------------------------------
c**   Free memory allocated (possibly) by the sequence number lists

      CALL freemem_obsort(klog_io, 'NSEQNO_OBSORT')
      CALL freemem_obsort(klog_io, 'CMP_SEQNO_LIST')

c-----------------------------------------------------------------------
c**   Print memory usage and stop timer

      CALL memory_usage(klog_io,'FINISH_OBSORT',0,0)

      t2 = iusrcl()

      if (myproc == 1) then
         write(NULOUT,9000) timediff(t1,t2)
      endif

      write(klog_io,9000) timediff(t1,t2)

 9000 format(1x,'=== Total time ',f10.4,' sec.')


      if (LD_close_logfile) then
c-----------------------------------------------------------------------
c**   Flush to the logfile BEFORE calling mpe_end()

         call flush(klog_io)

      endif


      if (LD_parallel_proc) then
c-----------------------------------------------------------------------
c*    End parallel processing

         CALL mpe_end(iret)

      endif

      if (LD_close_logfile) then
c-----------------------------------------------------------------------
c**   Close file (if we ever come here due to possible mpe_end()-call)

         close(klog_io)

      endif

      END SUBROUTINE finish_obsort


