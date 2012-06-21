SUBROUTINE bufr_traffic_info(&
    &log_io,&
    &obs, dim1_obs, max_number_of_obs,&
    &bufrlength, bufrnobs,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_bufrlength, new_bufrnobs)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomparallel, ONLY : nproc
USE yomstdin, ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io
INTEGER(KIND=JPIM), intent(in)    ::     dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(inout) :: obs(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)    :: bufrlength, bufrnobs
INTEGER(KIND=JPIM), intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(out)   :: new_bufrlength, new_bufrnobs
END SUBROUTINE bufr_traffic_info
