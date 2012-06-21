      SUBROUTINE vcma_traffic_info(
     $     log_io,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs)
      USE yomstdin, only : NUM_TIME_SLOTS
      USE yomvirt , only : vnproc, nrrpes
      USE yomparallel, only : nproc
      implicit none
      integer, intent(in)    :: log_io
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: cmalength, cmanobs
      integer, intent(out)   :: 
     $     SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: 
     $     RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)
      integer, intent(out)   :: new_cmalength, new_cmanobs
      END SUBROUTINE vcma_traffic_info
