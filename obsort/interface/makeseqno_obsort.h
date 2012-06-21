SUBROUTINE makeseqno_obsort(&
    &klog_io,&
    &kseqno_offset,&
    &bufrfile_in,&
    &bufr_in)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)       :: klog_io
INTEGER(KIND=JPIM), intent(inout)    :: kseqno_offset
character*(*), intent(in), OPTIONAL :: bufrfile_in(:)
INTEGER(KIND=JPIM), intent(in),       OPTIONAL :: bufr_in(:)
END SUBROUTINE makeseqno_obsort
