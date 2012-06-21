SUBROUTINE write_bufr(log_io, bufrlength, BUFR_OUTPUT_ARRAY)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io, bufrlength
INTEGER(KIND=JPIM), intent(in) :: BUFR_OUTPUT_ARRAY(:)
END SUBROUTINE write_bufr
