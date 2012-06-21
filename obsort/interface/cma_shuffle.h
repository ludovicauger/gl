SUBROUTINE cma_shuffle(&
    &log_io,&
    &kmax_msglen,&
    &tslot1, tslot2,&
    &obs, dim1_obs, max_number_of_obs,&
    &cmalength, cmanobs,&
    &CMA_INPUT_ARRAY,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_cmalength, new_cmanobs,&
    &CMA_OUTPUT_ARRAY)
#include "tsmbkind.h"

USE yomparallel, ONLY : nproc
USE yomstdin, ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(in)  :: kmax_msglen
INTEGER_M, intent(in)  :: tslot1, tslot2
INTEGER_M, intent(in)  :: dim1_obs, max_number_of_obs
INTEGER_M, intent(in)  :: obs(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)  :: cmalength, cmanobs
REAL_B, intent(in)     :: CMA_INPUT_ARRAY(:)
INTEGER_M, intent(in)  :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER_M, intent(in)  :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER_M, intent(in)  :: new_cmalength, new_cmanobs
REAL_B, intent(out)    :: CMA_OUTPUT_ARRAY(:)
END SUBROUTINE cma_shuffle
