      SUBROUTINE setup_comm_data(log_io, myproc, nproc, opponent)
      implicit none
      integer, intent(in) :: log_io, myproc, nproc
      integer, intent(out):: opponent(:)
      END SUBROUTINE setup_comm_data
