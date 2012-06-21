SUBROUTINE vcma_traffic_info(&
    &log_io,&
    &obs, dim1_obs, max_number_of_obs,&
    &cmalength, cmanobs,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_cmalength, new_cmanobs)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomstdin, only : NUM_TIME_SLOTS
USE yomvirt , only : vnproc, nrrpes
USE yomparallel, only : nproc

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io
INTEGER(KIND=JPIM), intent(in)    ::     dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(inout) :: obs(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)    :: cmalength, cmanobs
INTEGER(KIND=JPIM), intent(out)   :: &
    &SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(out)   :: &
    &RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(out)   :: new_cmalength, new_cmanobs
END SUBROUTINE vcma_traffic_info
