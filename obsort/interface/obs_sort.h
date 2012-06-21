      SUBROUTINE obs_sort(
     $     log_io,
     $     min_obstype_used, max_obstype_used,
     $     cmanobs,
     $     obs, dim1_obs, k_obs, max_number_of_obs,
     $     split_box, number_of_obs_per_box,
     $     box_weight)
      USE yomvirt, ONLY : vnprocA, vnprocB
      USE yomstdin, ONLY : NUM_TIME_SLOTS
      implicit none
      integer, intent(in)    :: log_io
      integer, intent(in)    :: min_obstype_used, max_obstype_used
      integer, intent(in)    :: dim1_obs, max_number_of_obs, k_obs
      integer, intent(in)    :: cmanobs
      integer, intent(inout) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(out)   :: 
     $     split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
      integer, intent(out)   ::
     $     number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
      real,    intent(out)   :: 
     $     box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
      END SUBROUTINE obs_sort
