SUBROUTINE optimal_msglen(log_io, &
    &MAX_MSGLEN, proposed_len,&
    &old_len)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io, proposed_len
INTEGER(KIND=JPIM), intent(inout) :: MAX_MSGLEN
INTEGER(KIND=JPIM), intent(out)   :: old_len
END SUBROUTINE optimal_msglen
