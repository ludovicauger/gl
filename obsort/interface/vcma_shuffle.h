SUBROUTINE vcma_shuffle(&
    &log_io,&
    &kmax_msglen,&
    &tslot1, tslot2,&
    &obs, dim1_obs, max_number_of_obs,&
    &cmalength, cmanobs,&
    &CMA_INPUT_ARRAY,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_cmalength, new_cmanobs,&
    &CMA_OUTPUT_ARRAY,&
    &cmaptr, cmalen)
#include "tsmbkind.h"

USE yomstdin,    only : NUM_TIME_SLOTS
USE yomvirt,     only : nrrpes, vnproc
USE yomparallel, only : nproc

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(in)  :: kmax_msglen
INTEGER_M, intent(in)  :: tslot1, tslot2
INTEGER_M, intent(in)  :: dim1_obs, max_number_of_obs
INTEGER_M, intent(in)  :: obs(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)  :: cmalength, cmanobs
REAL_B, intent(in)     :: CMA_INPUT_ARRAY(:)
INTEGER_M, intent(in)  :: &
    &SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
INTEGER_M, intent(in)  :: &
    &RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)
INTEGER_M, intent(in)  :: new_cmalength, new_cmanobs
REAL_B, intent(out)    :: CMA_OUTPUT_ARRAY(:)
INTEGER_M, intent(in)  :: cmaptr(nrrpes)
INTEGER_M, intent(in)  :: cmalen(nrrpes)
END SUBROUTINE vcma_shuffle
