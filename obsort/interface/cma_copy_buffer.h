      SUBROUTINE cma_copy_buffer(log_io,
     $     mypair, myproc,
     $     obs, dim1_obs, k_obs, number_of_obs,
     $     cmalength,
     $     CMA_INPUT_ARRAY,
     $     send_buffer,
     $     actual_len, offset)
      implicit none
      integer, intent(in)    :: log_io
      integer, intent(in)    :: mypair, myproc
      integer, intent(in)    :: dim1_obs, number_of_obs
      integer, intent(in)    :: obs(:,:)
      integer, intent(inout) :: k_obs
      integer, intent(in)    :: cmalength
      real, intent(in)       :: CMA_INPUT_ARRAY(:)
      real, intent(out)      :: send_buffer(:)
      integer, intent(out)   :: actual_len
      integer, intent(inout) :: offset
      END SUBROUTINE cma_copy_buffer
