SUBROUTINE bufrsort_prepare(     &
    &log_io, &
    &bufrlength, bufrnobs,&
    &BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
    &num_cmplist, BUFR_CMPLIST,&
    &obs, dim1_obs, k_obs, global_nobs)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) ::&
    &log_io,&
    &dim1_obs, global_nobs
INTEGER(KIND=JPIM), intent(in)  :: bufrlength, bufrnobs
INTEGER(KIND=JPIM), intent(in)  :: BUFR_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(in)  :: BUFR_INPUT_PTR(bufrnobs)
INTEGER(KIND=JPIM), intent(in)  :: BUFR_INPUT_LEN(bufrnobs)
INTEGER(KIND=JPIM), intent(in)  :: num_cmplist
INTEGER(KIND=JPIM), intent(out) :: BUFR_CMPLIST(num_cmplist, bufrnobs)
INTEGER(KIND=JPIM), intent(out) :: obs(dim1_obs, global_nobs)
INTEGER(KIND=JPIM), intent(in)  :: k_obs
END SUBROUTINE bufrsort_prepare
