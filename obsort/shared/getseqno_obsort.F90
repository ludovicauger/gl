SUBROUTINE getseqno_obsort(klog_io,kNUM_SEQNO_OBSORT,kNSEQNO_OBSORT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMSEQNO, ONLY : NSEQNO_OBSORT


IMPLICIT NONE


INTEGER(KIND=JPIM), intent(in)  :: klog_io
INTEGER(KIND=JPIM), intent(out) :: kNUM_SEQNO_OBSORT
INTEGER(KIND=JPIM), intent(out), optional :: kNSEQNO_OBSORT(:)


! === END OF INTERFACE BLOCK ===
INTEGER(KIND=JPIM) :: j, jlen

if (allocated(NSEQNO_OBSORT)) then
  kNUM_SEQNO_OBSORT = size(NSEQNO_OBSORT)
else
  kNUM_SEQNO_OBSORT = -1
endif

if (present(kNSEQNO_OBSORT)) then
  if (allocated(NSEQNO_OBSORT)) then
    jlen = min(size(NSEQNO_OBSORT),size(kNSEQNO_OBSORT))
    do j=1,jlen
      kNSEQNO_OBSORT(j) = NSEQNO_OBSORT(j)
    enddo
  endif
endif

END SUBROUTINE getseqno_obsort
