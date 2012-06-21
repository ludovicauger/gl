      SUBROUTINE cma_shuffle(
     $     log_io,
     $     kmax_msglen,
     $     tslot1, tslot2,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     CMA_INPUT_ARRAY,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs,
     $     CMA_OUTPUT_ARRAY)
      USE yomparallel, ONLY : nproc
      USE yomstdin, ONLY : NUM_TIME_SLOTS
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(in)  :: kmax_msglen
      integer, intent(in)  :: tslot1, tslot2
      integer, intent(in)  :: dim1_obs, max_number_of_obs
      integer, intent(in)  :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)  :: cmalength, cmanobs
      real, intent(in)     :: CMA_INPUT_ARRAY(:)
      integer, intent(in)  :: SEND_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(in)  :: RECV_TRAFFIC(2,nproc,NUM_TIME_SLOTS)
      integer, intent(in)  :: new_cmalength, new_cmanobs
      real, intent(out)    :: CMA_OUTPUT_ARRAY(:)
      END SUBROUTINE cma_shuffle
