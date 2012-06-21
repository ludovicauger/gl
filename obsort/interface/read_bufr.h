SUBROUTINE read_bufr(&
    &log_io,&
    &bufrlength, bufrnobs,&
    &BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
    &global_nobs, k_obs)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  ::&
    &log_io,&
    &bufrnobs
INTEGER_M, intent(inout) :: bufrlength
INTEGER_M, intent(out) :: BUFR_INPUT_ARRAY(:)
INTEGER_M, intent(out) :: BUFR_INPUT_PTR(bufrnobs)
INTEGER_M, intent(out) :: BUFR_INPUT_LEN(bufrnobs)
INTEGER_M, intent(out), OPTIONAL :: global_nobs
INTEGER_M, intent(out), OPTIONAL :: k_obs
END SUBROUTINE read_bufr
