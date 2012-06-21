      SUBROUTINE vmatchup(
     $     log_io, info, retcode,
     $     CMAFILE_IN, CMAFILE_OUT)
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: info(:), retcode
      character(len=*), intent(in)   , optional :: cmafile_in(:)
      character(len=*), intent(inout), optional :: cmafile_out
      END SUBROUTINE vmatchup
