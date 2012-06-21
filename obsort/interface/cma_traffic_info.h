      SUBROUTINE cma_traffic_info(
     $     log_io,
     $     LD_SORT,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs,
     $     no_external_traffic)
      USE yomparallel, ONLY : nproc
      USE yomstdin, ONLY : NUM_TIME_SLOTS
      implicit none
      integer, intent(in)    :: log_io
      logical, intent(in)    :: LD_SORT
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: cmalength, cmanobs
      REAL, intent(in)       :: CMA_INPUT_ARRAY(:)
      INTEGER, intent(in)    :: CMA_INPUT_PTR(cmanobs)
      integer, intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: new_cmalength, new_cmanobs
      logical, intent(out)   :: no_external_traffic
      END SUBROUTINE cma_traffic_info
