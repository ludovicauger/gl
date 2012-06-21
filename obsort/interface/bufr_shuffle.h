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
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomparallel, ONLY : nproc
USE yomstdin, ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(in)  :: kmax_msglen
INTEGER(KIND=JPIM), intent(in)  :: tslot1, tslot2
INTEGER(KIND=JPIM), intent(in)  :: dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in)  :: obs(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)  :: num_items
INTEGER(KIND=JPIM), intent(in)  :: bufrlength, bufrnobs
INTEGER(KIND=JPIM), intent(in), TARGET  :: BUFR_INPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(in), TARGET  :: &
    &BUFR_INPUT_LEN(num_items * bufrnobs) 
INTEGER(KIND=JPIM), intent(in)  :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(in)  :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(in)  :: new_bufrlength, new_bufrnobs
INTEGER(KIND=JPIM), intent(out), TARGET :: BUFR_OUTPUT_ARRAY(:)
INTEGER(KIND=JPIM), intent(out), TARGET :: &
    &BUFR_OUTPUT_LEN(num_items * new_bufrnobs)
END SUBROUTINE bufr_shuffle
