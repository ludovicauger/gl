      SUBROUTINE ifs_write(
     $     log_io,
     $     min_obstype_used, max_obstype_used,
     $     obs, dim1_obs, max_number_of_obs,
     $     split_box, number_of_obs_per_box,
     $     box_weight)
      USE yomvirt, only   : vnprocA, vnprocB
      USE YOMSTDIN , ONLY : NUM_TIME_SLOTS
      implicit none
      integer, intent(in) :: log_io
      integer, intent(in) :: min_obstype_used
      integer, intent(in) :: max_obstype_used
      integer, intent(in) :: dim1_obs, max_number_of_obs
      integer, intent(in) :: obs(dim1_obs, max_number_of_obs)
      integer, intent(in) :: 
     $     split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
      integer, intent(in) :: 
     $     number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
      real, intent(in)    ::
     $     box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
      END SUBROUTINE ifs_write
