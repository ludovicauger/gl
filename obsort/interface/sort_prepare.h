SUBROUTINE sort_prepare(     &
    &log_io, &
    &cmalength, CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
    &cmanobs,&
    &obs, dim1_obs, k_obs, global_nobs)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) ::&
    &log_io,&
    &cmalength, cmanobs,&
    &dim1_obs, global_nobs
REAL_B,    intent(in) ::  CMA_INPUT_ARRAY(:)
INTEGER_M, intent(in) ::  CMA_INPUT_PTR(:)
INTEGER_M, intent(out)::  obs(dim1_obs, global_nobs)
INTEGER_M, intent(in) ::  k_obs
END SUBROUTINE sort_prepare
