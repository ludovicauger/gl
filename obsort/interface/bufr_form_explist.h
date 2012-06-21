SUBROUTINE bufr_form_explist(log_io, &
    &num_cmplist, new_bufrnobs,&
    &BUFR_OUTPUT_CMPLIST,&
    &nobs_from_bufr)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
INTEGER_M, intent(in) :: num_cmplist, new_bufrnobs
INTEGER_M, intent(in) :: &
    &BUFR_OUTPUT_CMPLIST(num_cmplist, new_bufrnobs)
INTEGER_M, intent(out):: nobs_from_bufr
END SUBROUTINE bufr_form_explist
