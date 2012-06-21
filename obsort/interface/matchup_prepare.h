SUBROUTINE matchup_prepare(     &
    &log_io, &
    &CCMA_FLAG,&
    &cmalength, CMA_INPUT_ARRAY,&
    &cmanobs,&
    &obs, dim1_obs, k_obs, global_nobs,&
    &input)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) ::&
    &log_io,&
    &cmalength, cmanobs,&
    &dim1_obs, global_nobs
logical, intent(in) ::  CCMA_FLAG
REAL(KIND=JPRB),    intent(in) ::  CMA_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(out)::  obs(dim1_obs, global_nobs)
INTEGER(KIND=JPIM), intent(in) ::  k_obs
INTEGER(KIND=JPIM), intent(in), OPTIONAL :: input
END SUBROUTINE matchup_prepare
