      SUBROUTINE matchup(log_io, info, retcode,
     $     ccmafile_in,
     $     ecmafile_in,
     $     ccma_ddr, ccma,
     $     ecma_ddr, ecma,
     $     cmafile_out)
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: info(:), retcode
      character(len=*), intent(in)           :: ccmafile_in(:)
      character(len=*), intent(in)           :: ecmafile_in(:)
      real,          intent(in),    optional :: ccma_ddr(:)
      real,          intent(in),    optional, TARGET :: ccma(:)
      real,          intent(inout), optional :: ecma_ddr(:)
      real,          intent(inout), optional, TARGET :: ecma(:)
      character*(*), intent(inout), optional :: cmafile_out
      END SUBROUTINE matchup
