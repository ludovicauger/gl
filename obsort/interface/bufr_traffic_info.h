SUBROUTINE bufr_traffic_info(&
    &log_io,&
    &obs, dim1_obs, max_number_of_obs,&
    &bufrlength, bufrnobs,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_bufrlength, new_bufrnobs)
#include "tsmbkind.h"

USE yomparallel, ONLY : nproc
USE yomstdin, ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io
INTEGER_M, intent(in)    ::     dim1_obs, max_number_of_obs
INTEGER_M, intent(inout) :: obs(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)    :: bufrlength, bufrnobs
INTEGER_M, intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER_M, intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER_M, intent(out)   :: new_bufrlength, new_bufrnobs
END SUBROUTINE bufr_traffic_info
