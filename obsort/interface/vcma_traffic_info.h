SUBROUTINE vcma_traffic_info(&
    &log_io,&
    &obs, dim1_obs, max_number_of_obs,&
    &cmalength, cmanobs,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_cmalength, new_cmanobs)
#include "tsmbkind.h"

USE yomstdin, only : NUM_TIME_SLOTS
USE yomvirt , only : vnproc, nrrpes
USE yomparallel, only : nproc

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io
INTEGER_M, intent(in)    ::     dim1_obs, max_number_of_obs
INTEGER_M, intent(inout) :: obs(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)    :: cmalength, cmanobs
INTEGER_M, intent(out)   :: &
    &SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
INTEGER_M, intent(out)   :: &
    &RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)
INTEGER_M, intent(out)   :: new_cmalength, new_cmanobs
END SUBROUTINE vcma_traffic_info
