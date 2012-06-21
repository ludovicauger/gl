      SUBROUTINE bufr_copy_buffer(log_io,
     $     stage,
     $     mypair, myproc,
     $     obs, dim1_obs, k_obs, number_of_obs,
     $     length,
     $     BUFR_IN,
     $     send_buffer, 
     $     actual_len, offset,
     $     num_items)
      implicit none
      integer, intent(in)    :: log_io, stage
      integer, intent(in)    :: mypair, myproc
      integer, intent(in)    :: dim1_obs, number_of_obs
      integer, intent(in)    :: obs(:,:)
      integer, intent(inout) :: k_obs
      integer, intent(in)    :: length
      integer, intent(in)    :: BUFR_IN(:)
      integer, intent(out)   :: send_buffer(:)
      integer, intent(out)   :: actual_len
      integer, intent(inout) :: offset
      integer, intent(in)    :: num_items
      END SUBROUTINE bufr_copy_buffer
