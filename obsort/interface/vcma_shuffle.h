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
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomstdin,    only : NUM_TIME_SLOTS
USE yomvirt,     only : nrrpes, vnproc
USE yomparallel, only : nproc

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(in)  :: kmax_msglen
INTEGER(KIND=JPIM), intent(in)  :: tslot1, tslot2
INTEGER(KIND=JPIM), intent(in)  :: dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in)  :: obs(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)  :: cmalength, cmanobs
REAL(KIND=JPRB), intent(in)     :: CMA_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(in)  :: &
    &SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(in)  :: &
    &RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(in)  :: new_cmalength, new_cmanobs
REAL(KIND=JPRB), intent(out)    :: CMA_OUTPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(in)  :: cmaptr(nrrpes)
INTEGER(KIND=JPIM), intent(in)  :: cmalen(nrrpes)
END SUBROUTINE vcma_shuffle
