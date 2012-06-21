SUBROUTINE matchup_report(&
    &log_io, &
    &CCMA, ECMA,&
    &error_code)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
REAL(KIND=JPRB), intent(in)    :: CCMA(:)
REAL(KIND=JPRB), intent(inout) :: ECMA(:)
INTEGER(KIND=JPIM), intent(out):: error_code
END SUBROUTINE matchup_report
