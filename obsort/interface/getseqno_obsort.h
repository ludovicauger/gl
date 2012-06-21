SUBROUTINE getseqno_obsort(&
    &klog_io,&
    &kNUM_SEQNO_OBSORT,&
    &kNSEQNO_OBSORT)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: klog_io
INTEGER_M, intent(out) :: kNUM_SEQNO_OBSORT
INTEGER_M, intent(out), optional :: kNSEQNO_OBSORT(:)
END SUBROUTINE getseqno_obsort
