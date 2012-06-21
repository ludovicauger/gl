      SUBROUTINE vmatchup_traffic_info(
     $     log_io,
     $     obs_vcma, obs_cma,
     $     dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs)
      USE YOMPARALLEL, ONLY : NPROC
      implicit none
      integer, intent(in)    :: log_io
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(in)    :: obs_vcma(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: obs_cma (dim1_obs, max_number_of_obs)
      integer, intent(in)    :: cmalength, cmanobs
      integer, intent(out)   :: SEND_TRAFFIC(2,nproc)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc)
      integer, intent(out)   :: new_cmalength, new_cmanobs
      END SUBROUTINE vmatchup_traffic_info
