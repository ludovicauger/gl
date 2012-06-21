      MODULE yomseqno

      implicit none

c..   Belongs to OBSORT
c     (Sami Saarinen 22/9/1997)

      integer, parameter :: dim2_CMP_SEQNO_LIST = 4

      logical L_CMP_SEQNO_LIST
      integer NUM_CMP_SEQNO_LIST
      integer, allocatable :: CMP_SEQNO_LIST(:,:)

      integer, allocatable :: NSEQNO_OBSORT(:)

      END MODULE yomseqno
