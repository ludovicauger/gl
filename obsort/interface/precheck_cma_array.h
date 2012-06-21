SUBROUTINE precheck_cma_array(log_io, ddr_in)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
REAL(KIND=JPRB),    intent(in) :: ddr_in(:)
END SUBROUTINE precheck_cma_array
