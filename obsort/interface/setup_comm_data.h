      SUBROUTINE setup_comm_data(log_io, n, myproc, nproc, opponent)
      implicit none
      integer, intent(in) :: log_io, n, myproc, nproc
      integer, intent(out):: opponent(nproc)
      END SUBROUTINE setup_comm_data
