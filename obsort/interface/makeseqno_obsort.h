      SUBROUTINE makeseqno_obsort(
     $     klog_io,
     $     kseqno_offset,
     $     bufrfile_in,
     $     bufr_in)
      implicit none
      integer, intent(in)       :: klog_io
      integer, intent(inout)    :: kseqno_offset
      character*(*), intent(in), OPTIONAL :: bufrfile_in(:)
      integer, intent(in),       OPTIONAL :: bufr_in(:)
      END SUBROUTINE makeseqno_obsort
