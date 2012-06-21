      SUBROUTINE xcma_shuffle(
     $        log_io,
     $        kmax_msglen, bufmax,
     $        obs_vcma, obs_cma, dim1_obs, max_number_of_obs,
     $        sendset, recvset,
     $        cmalength, cmanobs,
     $        CMA_INPUT_ARRAY,
     $        SEND_TRAFFIC, RECV_TRAFFIC,
     $        new_cmalength, new_cmanobs,
     $        CMA_OUTPUT_ARRAY)
      USE YOMPARALLEL, ONLY : NPROC
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(in)  :: kmax_msglen, bufmax
      integer, intent(in)  :: dim1_obs, max_number_of_obs
      integer, intent(in)  :: obs_vcma(dim1_obs, max_number_of_obs)
      integer, intent(in)  :: obs_cma(dim1_obs, max_number_of_obs)
      integer, intent(in)  :: sendset(2,nproc), recvset(2,nproc)
      integer, intent(in)  :: cmalength, cmanobs
      real, intent(in)     :: CMA_INPUT_ARRAY(:)
      integer, intent(in)  :: SEND_TRAFFIC(2,nproc)
      integer, intent(in)  :: RECV_TRAFFIC(2,nproc)
      integer, intent(in)  :: new_cmalength, new_cmanobs
      real, intent(out)    :: CMA_OUTPUT_ARRAY(:)
      END SUBROUTINE xcma_shuffle
