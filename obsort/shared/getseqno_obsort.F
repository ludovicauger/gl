      SUBROUTINE getseqno_obsort(
     $     klog_io,
     $     kNUM_SEQNO_OBSORT,
     $     kNSEQNO_OBSORT)

      USE YOMSEQNO, ONLY : NSEQNO_OBSORT

      implicit none

      integer, intent(in)  :: klog_io
      integer, intent(out) :: kNUM_SEQNO_OBSORT
      integer, intent(out), optional :: kNSEQNO_OBSORT(:)

! === END OF INTERFACE BLOCK ===

      integer j, jlen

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
