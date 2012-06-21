SUBROUTINE bufr_form_explist(log_io, &
    &num_cmplist, new_bufrnobs,&
    &BUFR_OUTPUT_CMPLIST,&
    &nobs_from_bufr)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
INTEGER(KIND=JPIM), intent(in) :: num_cmplist, new_bufrnobs
INTEGER(KIND=JPIM), intent(in) :: &
    &BUFR_OUTPUT_CMPLIST(num_cmplist, new_bufrnobs)
INTEGER(KIND=JPIM), intent(out):: nobs_from_bufr
END SUBROUTINE bufr_form_explist
