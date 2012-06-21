      SUBROUTINE mapsort(log_io, info, retcode,
     $     bufr_in,  bufrfile_in,
     $     bufr_out, bufrfile_out,
     $     ddr_in,  cma_in,  cmafile_in,
     $     ddr_out, cma_out, cmafile_out)
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: info(:), retcode
      integer,       intent(inout), optional, TARGET  :: bufr_in(:)
      character*(*), intent(in),    optional  :: bufrfile_in(:)
      integer,       intent(out),    optional, TARGET :: bufr_out(:)
      character*(*), intent(inout),  optional :: bufrfile_out
      real,          intent(in), optional    :: ddr_in(:)
      real,          intent(inout), optional, TARGET :: cma_in(:)
      character*(*), intent(in), optional    :: cmafile_in(:)
      real,          intent(out), optional   :: ddr_out(:)
      real,          intent(out), optional, TARGET   :: cma_out(:)
      character*(*), intent(inout), optional :: cmafile_out
      END SUBROUTINE mapsort
