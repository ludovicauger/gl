SUBROUTINE bufr_ptrlen_update(&
    &log_io,&
    &bufrnobs,&
    &BUFR_INPUT_PTR, BUFR_INPUT_LEN,&
    &obs, dim1_obs, global_nobs)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io, dim1_obs, global_nobs
INTEGER_M, intent(in)  :: bufrnobs
INTEGER_M, intent(in)  :: BUFR_INPUT_PTR(bufrnobs)
INTEGER_M, intent(in)  :: BUFR_INPUT_LEN(bufrnobs)
INTEGER_M, intent(inout) :: obs(dim1_obs, global_nobs)
END SUBROUTINE bufr_ptrlen_update


