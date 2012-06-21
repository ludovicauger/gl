SUBROUTINE cma_copy_buffer(log_io,&
    &mypair, myproc,&
    &obs, dim1_obs, k_obs, number_of_obs,&
    &cmalength,&
    &CMA_INPUT_ARRAY,&
    &send_buffer,&
    &actual_len, offset)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io
INTEGER_M, intent(in)    :: mypair, myproc
INTEGER_M, intent(in)    :: dim1_obs, number_of_obs
INTEGER_M, intent(in)    :: obs(:,:)
INTEGER_M, intent(inout) :: k_obs
INTEGER_M, intent(in)    :: cmalength
REAL_B, intent(in)       :: CMA_INPUT_ARRAY(:)
REAL_B, intent(out)      :: send_buffer(:)
INTEGER_M, intent(out)   :: actual_len
INTEGER_M, intent(inout) :: offset
END SUBROUTINE cma_copy_buffer
