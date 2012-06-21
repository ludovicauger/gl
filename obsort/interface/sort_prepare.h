SUBROUTINE sort_prepare(     &
    &log_io, &
    &cmalength, CMA_INPUT_ARRAY, CMA_INPUT_PTR,&
    &cmanobs,&
    &obs, dim1_obs, k_obs, global_nobs)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) ::&
    &log_io,&
    &cmalength, cmanobs,&
    &dim1_obs, global_nobs
REAL(KIND=JPRB),    intent(in) ::  CMA_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(in) ::  CMA_INPUT_PTR(:)
INTEGER(KIND=JPIM), intent(out)::  obs(dim1_obs, global_nobs)
INTEGER(KIND=JPIM), intent(in) ::  k_obs
END SUBROUTINE sort_prepare
