SUBROUTINE setup_comm_data(log_io, myproc, nproc, opponent)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io, myproc, nproc
INTEGER(KIND=JPIM), intent(out):: opponent(:)
END SUBROUTINE setup_comm_data
