SUBROUTINE obs_matchup(&
    &log_io,&
    &cmanobs,&
    &obs, dim1_obs, k_obs, max_number_of_obs,&
    &obs_Ecma, dim1_obs_Ecma, Ecmanobs)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io, cmanobs
INTEGER_M, intent(in)    :: dim1_obs, k_obs, max_number_of_obs
INTEGER_M, intent(inout) :: obs(dim1_obs,max_number_of_obs)
INTEGER_M, intent(in)    ::          dim1_obs_Ecma, Ecmanobs
INTEGER_M, intent(inout) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)
END SUBROUTINE obs_matchup
