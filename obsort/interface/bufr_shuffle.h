SUBROUTINE bufr_shuffle(&
    &log_io,&
    &kmax_msglen, &
    &tslot1, tslot2,&
    &obs, dim1_obs, max_number_of_obs,&
    &bufrlength, bufrnobs,&
    &BUFR_INPUT_ARRAY, BUFR_INPUT_LEN,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_bufrlength, new_bufrnobs,&
    &BUFR_OUTPUT_ARRAY, BUFR_OUTPUT_LEN,&
    &num_items)
#include "tsmbkind.h"

USE yomparallel, ONLY : nproc
USE yomstdin, ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(in)  :: kmax_msglen
INTEGER_M, intent(in)  :: tslot1, tslot2
INTEGER_M, intent(in)  :: dim1_obs, max_number_of_obs
INTEGER_M, intent(in)  :: obs(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)  :: num_items
INTEGER_M, intent(in)  :: bufrlength, bufrnobs
INTEGER_M, intent(in), TARGET  :: BUFR_INPUT_ARRAY(:)
INTEGER_M, intent(in), TARGET  :: &
    &BUFR_INPUT_LEN(num_items * bufrnobs) 
INTEGER_M, intent(in)  :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER_M, intent(in)  :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER_M, intent(in)  :: new_bufrlength, new_bufrnobs
INTEGER_M, intent(out), TARGET :: BUFR_OUTPUT_ARRAY(:)
INTEGER_M, intent(out), TARGET :: &
    &BUFR_OUTPUT_LEN(num_items * new_bufrnobs)
END SUBROUTINE bufr_shuffle
