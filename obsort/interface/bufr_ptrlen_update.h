SUBROUTINE bufr_ptrlen_update(&
    &log_io,&
    &bufrnobs,&
    &BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
    &obs, dim1_obs, global_nobs)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io, dim1_obs, global_nobs
INTEGER(KIND=JPIM), intent(in)  :: bufrnobs
INTEGER(KIND=JPIM), intent(in)  :: BUFR_INPUT_PTR(bufrnobs)
INTEGER(KIND=JPIM), intent(in)  :: BUFR_INPUT_LEN(bufrnobs)
INTEGER(KIND=JPIM), intent(inout) :: obs(dim1_obs, global_nobs)
END SUBROUTINE bufr_ptrlen_update


