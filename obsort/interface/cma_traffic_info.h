SUBROUTINE cma_traffic_info(&
    &log_io,&
    &LD_SORT,&
    &obs, dim1_obs, max_number_of_obs,&
    &cmalength, cmanobs,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_cmalength, new_cmanobs)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomstdin   , only : NUM_TIME_SLOTS
USE yomparallel, only : nproc

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io
logical, intent(in)    :: LD_SORT
INTEGER(KIND=JPIM), intent(in)    ::     dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(inout) :: obs(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)    :: cmalength, cmanobs
INTEGER(KIND=JPIM), intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(out)   :: new_cmalength, new_cmanobs
END SUBROUTINE cma_traffic_info
