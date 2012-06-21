SUBROUTINE vmatchup_traffic_info(&
    &log_io,&
    &obs_vcma, obs_cma,&
    &dim1_obs, max_number_of_obs,&
    &cmalength, cmanobs,&
    &SEND_TRAFFIC, RECV_TRAFFIC,&
    &new_cmalength, new_cmanobs)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE YOMPARALLEL, ONLY : NPROC

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io
INTEGER(KIND=JPIM), intent(in)    ::     dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in)    :: obs_vcma(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)    :: obs_cma (dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in)    :: cmalength, cmanobs
INTEGER(KIND=JPIM), intent(out)   :: SEND_TRAFFIC(2,nproc)
INTEGER(KIND=JPIM), intent(out)   :: RECV_TRAFFIC(2,nproc)
INTEGER(KIND=JPIM), intent(out)   :: new_cmalength, new_cmanobs
END SUBROUTINE vmatchup_traffic_info
