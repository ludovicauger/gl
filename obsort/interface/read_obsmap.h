      SUBROUTINE read_obsmap(
     $     log_io, retcode,
     $     obs)
      implicit none
      integer, intent(in)              :: log_io
      integer, intent(out)             :: retcode
      integer, intent(inout), optional :: obs(:,:)
      END SUBROUTINE read_obsmap
