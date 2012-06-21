      SUBROUTINE matchup(log_io, info, retcode,
     $     cmafile_in,
     $     ccma_ddr, ccma,
     $     ecma_ddr, ecma,
     $     cmafile_out)
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: info(:), retcode
      character*(*), intent(in),    optional :: cmafile_in(:)
      real,          intent(in),    optional :: ccma_ddr(:)
      real,          intent(in),    optional, TARGET :: ccma(:)
      real,          intent(inout), optional :: ecma_ddr(:)
      real,          intent(inout), optional, TARGET :: ecma(:)
      character*(*), intent(inout), optional :: cmafile_out
      END SUBROUTINE matchup
