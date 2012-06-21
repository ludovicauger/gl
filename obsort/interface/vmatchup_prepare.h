SUBROUTINE vmatchup_prepare(     &
    &log_io, &
    &cmanobs,&
    &CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
    &obs_vcma, dim1_obs, global_nobs)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) ::&
    &log_io,&
    &cmanobs,&
    &dim1_obs, global_nobs
REAL_B,    intent(in) ::  CMA_INPUT_ARRAY(:)
INTEGER_M, intent(in) ::  CMA_INPUT_PTR(:)
INTEGER_M, intent(out)::  obs_vcma(dim1_obs, global_nobs)
END SUBROUTINE vmatchup_prepare
