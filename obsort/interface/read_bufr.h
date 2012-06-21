SUBROUTINE read_bufr(&
    &log_io,&
    &bufrlength, bufrnobs,&
    &BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
    &global_nobs, k_obs)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  ::&
    &log_io,&
    &bufrnobs
INTEGER(KIND=JPIM), intent(inout) :: bufrlength
INTEGER(KIND=JPIM), intent(out) :: BUFR_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(out) :: BUFR_INPUT_PTR(bufrnobs)
INTEGER(KIND=JPIM), intent(out) :: BUFR_INPUT_LEN(bufrnobs)
INTEGER(KIND=JPIM), intent(out), OPTIONAL :: global_nobs
INTEGER(KIND=JPIM), intent(out), OPTIONAL :: k_obs
END SUBROUTINE read_bufr
