SUBROUTINE finish_obsort(&
     &klog_io, &
     &LD_close_logfile, LD_lib_option, LD_parallel_proc,&
     &kerror_code)


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE PARKIND2  ,ONLY : JPRH

USE YOMPARALLEL, ONLY : MYPROC
USE YOMSTDIN , ONLY : NULOUT, use_newcmaio
USE MPL_MODULE


IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in)  :: klog_io
logical, intent(in)  :: LD_close_logfile
logical, intent(in)  :: LD_lib_option, LD_parallel_proc
INTEGER(KIND=JPIM), intent(out) :: kerror_code



! === END OF INTERFACE BLOCK ===
INTERFACE
#include "memory_usage.h"
#include "freemem_obsort.h"
END INTERFACE

INTEGER(KIND=JPIM) :: iret
INTEGER(KIND=JPIM) :: t1, t2, iusrcl
common/yom_obsort_timer/ t1, t2
external iusrcl
REAL(KIND=JPRH) :: timediff
timediff(t1,t2) = dble(t2-t1)/1000.0_JPRB

!-----------------------------------------------------------------------
!**   Print a sort of banner

write(klog_io,'(//,10x,a,//)') '*** FINISH_OBSORT ***'

kerror_code = 0

if (use_newcmaio) call cma_wrapup(iret)

!-----------------------------------------------------------------------

if (LD_parallel_proc) then
  if (.not. LD_lib_option) then
!-----------------------------------------------------------------------
!**   Wait until all processors have reached this place

    call mpl_barrier

  endif
endif

!-----------------------------------------------------------------------
!**   Free memory allocated (possibly) by the sequence number lists

CALL freemem_obsort(klog_io, 'NSEQNO_OBSORT')
CALL freemem_obsort(klog_io, 'CMP_SEQNO_LIST')

!-----------------------------------------------------------------------
!**   Print memory usage and stop timer

CALL memory_usage(klog_io,'FINISH_OBSORT',0,0)

t2 = iusrcl()

if (myproc == 1) then
  write(NULOUT,9000) timediff(t1,t2)
endif

write(klog_io,9000) timediff(t1,t2)

9000 format(1x,'=== Total time ',f10.4,' sec.')


if (LD_close_logfile) then
!-----------------------------------------------------------------------
!**   Flush to the logfile BEFORE calling mpl_end()

  call flush(klog_io)

endif


if (LD_parallel_proc) then
!-----------------------------------------------------------------------
!*    End parallel processing

  CALL mpl_end

endif

if (LD_close_logfile) then
!-----------------------------------------------------------------------
!**   Close file (if we ever come here due to possible mpl_end()-call)

  close(klog_io)

endif

END SUBROUTINE finish_obsort



