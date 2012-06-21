SUBROUTINE xcma_shuffle(&
       &log_io,&
       &kmax_msglen, bufmax,&
       &obs_vcma, obs_cma, dim1_obs, max_number_of_obs,&
       &sendset, recvset,&
       &cmalength, cmanobs,&
       &CMA_INPUT_ARRAY,&
       &SEND_TRAFFIC, RECV_TRAFFIC,&
       &new_cmalength, new_cmanobs,&
       &CMA_OUTPUT_ARRAY)
#include "tsmbkind.h"

USE YOMPARALLEL, ONLY : NPROC

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(in)  :: kmax_msglen, bufmax
INTEGER_M, intent(in)  :: dim1_obs, max_number_of_obs
INTEGER_M, intent(in)  :: obs_vcma(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)  :: obs_cma(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in)  :: sendset(2,nproc), recvset(2,nproc)
INTEGER_M, intent(in)  :: cmalength, cmanobs
REAL_B, intent(in)     :: CMA_INPUT_ARRAY(:)
INTEGER_M, intent(in)  :: SEND_TRAFFIC(2,nproc)
INTEGER_M, intent(in)  :: RECV_TRAFFIC(2,nproc)
INTEGER_M, intent(in)  :: new_cmalength, new_cmanobs
REAL_B, intent(out)    :: CMA_OUTPUT_ARRAY(:)
END SUBROUTINE xcma_shuffle
