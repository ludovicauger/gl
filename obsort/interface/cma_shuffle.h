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
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomparallel, ONLY : nproc
USE yomstdin, ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(in)  :: kmax_msglen
INTEGER(KIND=JPIM), intent(in)  :: tslot1, tslot2
INTEGER(KIND=JPIM), intent(in)  :: dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in)  :: obs(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)  :: cmalength, cmanobs
REAL(KIND=JPRB), intent(in)     :: CMA_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(in)  :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(in)  :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(in)  :: new_cmalength, new_cmanobs
REAL(KIND=JPRB), intent(out)    :: CMA_OUTPUT_ARRAY(:)
END SUBROUTINE cma_shuffle
