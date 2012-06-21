SUBROUTINE bufrsort_prepare(     &
    &log_io, &
    &bufrlength, bufrnobs,&
    &BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
    &num_cmplist, BUFR_CMPLIST,&
    &obs, dim1_obs, k_obs, global_nobs)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) ::&
    &log_io,&
    &dim1_obs, global_nobs
INTEGER_M, intent(in)  :: bufrlength, bufrnobs
INTEGER_M, intent(in)  :: BUFR_INPUT_ARRAY(:)
INTEGER_M, intent(in)  :: BUFR_INPUT_PTR(bufrnobs)
INTEGER_M, intent(in)  :: BUFR_INPUT_LEN(bufrnobs)
INTEGER_M, intent(in)  :: num_cmplist
INTEGER_M, intent(out) :: BUFR_CMPLIST(num_cmplist, bufrnobs)
INTEGER_M, intent(out) :: obs(dim1_obs, global_nobs)
INTEGER_M, intent(in)  :: k_obs
END SUBROUTINE bufrsort_prepare
