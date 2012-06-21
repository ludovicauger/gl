SUBROUTINE precheck_bufr_array(log_io, BUFR_IN)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
INTEGER(KIND=JPIM), intent(in) :: BUFR_IN(:)
END SUBROUTINE precheck_bufr_array
