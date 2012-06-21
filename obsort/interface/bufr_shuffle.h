      SUBROUTINE bufr_shuffle(
     $     log_io,
     $     kmax_msglen, 
     $     tslot1, tslot2,
     $     obs, dim1_obs, max_number_of_obs,
     $     bufrlength, bufrnobs,
     $     BUFR_INPUT_ARRAY, BUFR_INPUT_LEN,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_bufrlength, new_bufrnobs,
     $     BUFR_OUTPUT_ARRAY, BUFR_OUTPUT_LEN,
     $     num_items)
      USE yomparallel, ONLY : nproc
      USE yomstdin, ONLY : NUM_TIME_SLOTS
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(in)  :: kmax_msglen
      integer, intent(in)  :: tslot1, tslot2
      integer, intent(in)  :: dim1_obs, max_number_of_obs
      integer, intent(in)  :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)  :: num_items
      integer, intent(in)  :: bufrlength, bufrnobs
      integer, intent(in), TARGET  :: BUFR_INPUT_ARRAY(:)
      integer, intent(in), TARGET  :: 
     $     BUFR_INPUT_LEN(num_items * bufrnobs) 
      integer, intent(in)  :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(in)  :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(in)  :: new_bufrlength, new_bufrnobs
      integer, intent(out), TARGET :: BUFR_OUTPUT_ARRAY(:)
      integer, intent(out), TARGET :: 
     $     BUFR_OUTPUT_LEN(num_items * new_bufrnobs)
      END SUBROUTINE bufr_shuffle
