      SUBROUTINE cma_traffic_info(
     $     log_io,
     $     LD_SORT,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs)
      USE yomstdin   , only : NUM_TIME_SLOTS
      USE yomparallel, only : nproc
      implicit none
      integer, intent(in)    :: log_io
      logical, intent(in)    :: LD_SORT
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: cmalength, cmanobs
      integer, intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: new_cmalength, new_cmanobs
      END SUBROUTINE cma_traffic_info
