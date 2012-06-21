SUBROUTINE cma2cma(log_io,&
    &input, output,&
    &ddrlength,&
    &error_code)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
INTEGER(KIND=JPIM), intent(in) :: input, output
INTEGER(KIND=JPIM), intent(in) :: ddrlength
INTEGER(KIND=JPIM), intent(out):: error_code
END SUBROUTINE cma2cma
