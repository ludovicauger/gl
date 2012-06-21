SUBROUTINE matchup(log_io, info, retcode,&
    &ccmafile_in,&
    &ecmafile_in,&
    &ccma_ddr, ccma,&
    &ecma_ddr, ecma,&
    &cmafile_out)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(out) :: info(:), retcode
character(len=*), intent(in)           :: ccmafile_in(:)
character(len=*), intent(in)           :: ecmafile_in(:)
REAL(KIND=JPRB),          intent(in),    optional :: ccma_ddr(:)
REAL(KIND=JPRB),          intent(in),    optional, TARGET :: ccma(:)
REAL(KIND=JPRB),          intent(inout), optional :: ecma_ddr(:)
REAL(KIND=JPRB),          intent(inout), optional, TARGET :: ecma(:)
character*(*), intent(inout), optional :: cmafile_out
END SUBROUTINE matchup
