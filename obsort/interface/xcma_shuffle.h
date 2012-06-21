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
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMPARALLEL, ONLY : NPROC

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(in)  :: kmax_msglen, bufmax
INTEGER(KIND=JPIM), intent(in)  :: dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in)  :: obs_vcma(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)  :: obs_cma(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)  :: sendset(2,nproc), recvset(2,nproc)
INTEGER(KIND=JPIM), intent(in)  :: cmalength, cmanobs
REAL(KIND=JPRB), intent(in)     :: CMA_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(in)  :: SEND_TRAFFIC(2,nproc)
INTEGER(KIND=JPIM), intent(in)  :: RECV_TRAFFIC(2,nproc)
INTEGER(KIND=JPIM), intent(in)  :: new_cmalength, new_cmanobs
REAL(KIND=JPRB), intent(out)    :: CMA_OUTPUT_ARRAY(:)
END SUBROUTINE xcma_shuffle
