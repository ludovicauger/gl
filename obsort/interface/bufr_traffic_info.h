      SUBROUTINE bufr_traffic_info(
     $     log_io,
     $     obs, dim1_obs, max_number_of_obs,
     $     bufrlength, bufrnobs,
     $     BUFR_INPUT_PTR, BUFR_INPUT_LEN,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_bufrlength, new_bufrnobs)
      USE yomparallel, ONLY : nproc
      USE yomstdin, ONLY : NUM_TIME_SLOTS
      implicit none
      integer, intent(in)    :: log_io
      integer, intent(in)    ::     dim1_obs, max_number_of_obs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)    :: bufrlength, bufrnobs
      INTEGER, intent(in)    :: BUFR_INPUT_PTR(bufrnobs)
      INTEGER, intent(in)    :: BUFR_INPUT_LEN(bufrnobs)
      integer, intent(out)   :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(out)   :: new_bufrlength, new_bufrnobs
      END SUBROUTINE bufr_traffic_info
