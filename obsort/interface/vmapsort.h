      SUBROUTINE vmapsort(log_io, info, retcode,
     $     obs, 
     $     CMA_INPUT_ARRAY, CMA_INPUT_PTR,
     $     split_box, number_of_obs_per_box, box_weight,
     $     CMA_DDRS,
     $     cmafile_out)
      USE yomvirt,  only : vnprocA,vnprocB
      USE yomstdin, only : NUM_TIME_SLOTS
      implicit none
      integer, intent(in)  :: log_io
      integer, intent(out) :: info(:), retcode
      integer,       intent(inout)   :: obs(:,:)
      real,          intent(in)      :: CMA_INPUT_ARRAY(:)
      integer,       intent(in)      :: CMA_INPUT_PTR(:)
      integer,       intent(in)      :: 
     $     split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
      integer,       intent(in)      ::  
     $     number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
      real,          intent(in)      ::    
     $     box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
      real,          intent(inout)   :: CMA_DDRS(:,0:)
      character(len=*), intent(in), optional :: cmafile_out
      END SUBROUTINE vmapsort
