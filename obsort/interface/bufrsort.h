      SUBROUTINE bufrsort(log_io, info, retcode,
     $     bufr_in,  bufrfile_in,
     $     bufr_out, bufrfile_out)
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: info(:), retcode
      integer,       intent(inout), optional, TARGET  :: bufr_in(:)
      character*(*), intent(in),    optional  :: bufrfile_in(:)
      integer,       intent(out),    optional, TARGET :: bufr_out(:)
      character*(*), intent(inout),  optional :: bufrfile_out
      END SUBROUTINE bufrsort
