SUBROUTINE obs_matchup(&
    &log_io,&
    &cmanobs,&
    &obs, dim1_obs, k_obs, max_number_of_obs,&
    &obs_Ecma, dim1_obs_Ecma, Ecmanobs)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io, cmanobs
INTEGER(KIND=JPIM), intent(in)    :: dim1_obs, k_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(inout) :: obs(dim1_obs,max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)    ::          dim1_obs_Ecma, Ecmanobs
INTEGER(KIND=JPIM), intent(inout) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)
END SUBROUTINE obs_matchup
