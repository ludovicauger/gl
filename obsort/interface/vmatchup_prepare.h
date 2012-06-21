SUBROUTINE vmatchup_prepare(     &
    &log_io, &
    &cmanobs,&
    &CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
    &obs_vcma, dim1_obs, global_nobs)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) ::&
    &log_io,&
    &cmanobs,&
    &dim1_obs, global_nobs
REAL(KIND=JPRB),    intent(in) ::  CMA_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(in) ::  CMA_INPUT_PTR(:)
INTEGER(KIND=JPIM), intent(out)::  obs_vcma(dim1_obs, global_nobs)
END SUBROUTINE vmatchup_prepare
