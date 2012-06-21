SUBROUTINE bufr_copy_buffer(log_io,&
    &stage,&
    &mypair, myproc,&
    &obs, dim1_obs, k_obs, number_of_obs,&
    &length,&
    &BUFR_IN,&
    &send_buffer, &
    &actual_len, offset,&
    &num_items)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io, stage
INTEGER_M, intent(in)    :: mypair, myproc
INTEGER_M, intent(in)    :: dim1_obs, number_of_obs
INTEGER_M, intent(in)    :: obs(:,:)
INTEGER_M, intent(inout) :: k_obs
INTEGER_M, intent(in)    :: length
INTEGER_M, intent(in)    :: BUFR_IN(:)
INTEGER_M, intent(out)   :: send_buffer(:)
INTEGER_M, intent(out)   :: actual_len
INTEGER_M, intent(inout) :: offset
INTEGER_M, intent(in)    :: num_items
END SUBROUTINE bufr_copy_buffer
