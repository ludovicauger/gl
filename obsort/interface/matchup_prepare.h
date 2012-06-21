SUBROUTINE matchup_prepare(     &
    &log_io, &
    &CCMA_FLAG,&
    &cmalength, CMA_INPUT_ARRAY,&
    &cmanobs,&
    &obs, dim1_obs, k_obs, global_nobs,&
    &input)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) ::&
    &log_io,&
    &cmalength, cmanobs,&
    &dim1_obs, global_nobs
logical, intent(in) ::  CCMA_FLAG
REAL_B,    intent(in) ::  CMA_INPUT_ARRAY(:)
INTEGER_M, intent(out)::  obs(dim1_obs, global_nobs)
INTEGER_M, intent(in) ::  k_obs
INTEGER_M, intent(in), OPTIONAL :: input
END SUBROUTINE matchup_prepare
