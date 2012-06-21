SUBROUTINE makeseqno_obsort(&
    &klog_io,&
    &kseqno_offset,&
    &bufrfile_in,&
    &bufr_in)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)       :: klog_io
INTEGER_M, intent(inout)    :: kseqno_offset
character*(*), intent(in), OPTIONAL :: bufrfile_in(:)
INTEGER_M, intent(in),       OPTIONAL :: bufr_in(:)
END SUBROUTINE makeseqno_obsort
