SUBROUTINE matchup(log_io, info, retcode,&
    &ccmafile_in,&
    &ecmafile_in,&
    &ccma_ddr, ccma,&
    &ecma_ddr, ecma,&
    &cmafile_out)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(out) :: info(:), retcode
character(len=*), intent(in)           :: ccmafile_in(:)
character(len=*), intent(in)           :: ecmafile_in(:)
REAL_B,          intent(in),    optional :: ccma_ddr(:)
REAL_B,          intent(in),    optional, TARGET :: ccma(:)
REAL_B,          intent(inout), optional :: ecma_ddr(:)
REAL_B,          intent(inout), optional, TARGET :: ecma(:)
character*(*), intent(inout), optional :: cmafile_out
END SUBROUTINE matchup
