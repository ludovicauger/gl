SUBROUTINE matchup_perform(&
    &log_io, ddrlength,&
    &cmalength, cmanobs,&
    &CCMA_ARRAY,&
    &Ecmalength,  Ecmanobs,&
    &ECMA_ARRAY,&
    &obs_Ecma, dim1_obs_Ecma,&
    &input, output)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io, ddrlength
INTEGER(KIND=JPIM), intent(in) :: cmalength, cmanobs
REAL(KIND=JPRB), intent(in)    :: CCMA_ARRAY(:)
INTEGER(KIND=JPIM), intent(in) :: Ecmalength
REAL(KIND=JPRB), intent(inout) :: ECMA_ARRAY(:)
INTEGER(KIND=JPIM), intent(in) ::          dim1_obs_Ecma, Ecmanobs
INTEGER(KIND=JPIM), intent(in) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)
INTEGER(KIND=JPIM), intent(in), OPTIONAL :: input, output
END SUBROUTINE matchup_perform
