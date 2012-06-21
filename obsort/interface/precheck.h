SUBROUTINE precheck(log_io, &
    &DDR_IN, BUFR_IN)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
REAL(KIND=JPRB),    intent(in), OPTIONAL :: DDR_IN(:)
INTEGER(KIND=JPIM), intent(in), OPTIONAL :: BUFR_IN(:)
END SUBROUTINE precheck
