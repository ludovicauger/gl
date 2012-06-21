SUBROUTINE vmatchup_traffic_info(&
    &log_io,&
    &obs_vcma, obs_cma,&
    &dim1_obs, max_number_of_obs,&
    &cmalength, cmanobs,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_cmalength, new_cmanobs)
#include "tsmbkind.h"

USE YOMPARALLEL, ONLY : NPROC

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io
INTEGER_M, intent(in)    ::     dim1_obs, max_number_of_obs
INTEGER_M, intent(in)    :: obs_vcma(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)    :: obs_cma (dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)    :: cmalength, cmanobs
INTEGER_M, intent(out)   :: SEND_TRAFFIC(2,nproc)
INTEGER_M, intent(out)   :: RECV_TRAFFIC(2,nproc)
INTEGER_M, intent(out)   :: new_cmalength, new_cmanobs
END SUBROUTINE vmatchup_traffic_info
