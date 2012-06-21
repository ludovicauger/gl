SUBROUTINE matchup_perform(&
    &log_io, ddrlength,&
    &cmalength, cmanobs,&
    &CCMA_ARRAY,&
    &Ecmalength,  Ecmanobs,&
    &ECMA_ARRAY,&
    &obs_Ecma, dim1_obs_Ecma,&
    &input, output)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io, ddrlength
INTEGER_M, intent(in) :: cmalength, cmanobs
REAL_B, intent(in)    :: CCMA_ARRAY(:)
INTEGER_M, intent(in) :: Ecmalength
REAL_B, intent(inout) :: ECMA_ARRAY(:)
INTEGER_M, intent(in) ::          dim1_obs_Ecma, Ecmanobs
INTEGER_M, intent(in) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)
INTEGER_M, intent(in), OPTIONAL :: input, output
END SUBROUTINE matchup_perform
