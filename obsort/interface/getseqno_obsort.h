SUBROUTINE getseqno_obsort(&
    &klog_io,&
    &kNUM_SEQNO_OBSORT,&
    &kNSEQNO_OBSORT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: klog_io
INTEGER(KIND=JPIM), intent(out) :: kNUM_SEQNO_OBSORT
INTEGER(KIND=JPIM), intent(out), optional :: kNSEQNO_OBSORT(:)
END SUBROUTINE getseqno_obsort
