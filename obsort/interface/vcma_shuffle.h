      SUBROUTINE vcma_shuffle(
     $     log_io,
     $     kmax_msglen,
     $     tslot1, tslot2,
     $     obs, dim1_obs, max_number_of_obs,
     $     cmalength, cmanobs,
     $     CMA_INPUT_ARRAY,
     $     SEND_TRAFFIC, RECV_TRAFFIC,
     $     new_cmalength, new_cmanobs,
     $     CMA_OUTPUT_ARRAY,
     $     cmaptr, cmalen)
      USE yomstdin,    only : NUM_TIME_SLOTS
      USE yomvirt,     only : nrrpes, vnproc
      USE yomparallel, only : nproc
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(in)  :: kmax_msglen
      integer, intent(in)  :: tslot1, tslot2
      integer, intent(in)  :: dim1_obs, max_number_of_obs
      integer, intent(in)  :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in)  :: cmalength, cmanobs
      real, intent(in)     :: CMA_INPUT_ARRAY(:)
      integer, intent(in)  :: 
     $     SEND_TRAFFIC(2,vnproc,NUM_TIME_SLOTS)
      integer, intent(in)  :: 
     $     RECV_TRAFFIC(2, nproc,nrrpes,NUM_TIME_SLOTS)
      integer, intent(in)  :: new_cmalength, new_cmanobs
      real, intent(out)    :: CMA_OUTPUT_ARRAY(:)
      integer, intent(in)  :: cmaptr(nrrpes)
      integer, intent(in)  :: cmalen(nrrpes)
      END SUBROUTINE vcma_shuffle
