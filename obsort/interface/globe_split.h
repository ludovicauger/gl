      SUBROUTINE globe_split(log_io,
     I     min_obstype_used, max_obstype_used,
     B     obs, dim1_obs, number_of_obs,
     O     split_box, number_of_obs_per_box, 
     O     box_weight)
      USE yomvirt, only : vnprocA, vnprocB
      implicit none
      integer, intent(in)    :: log_io
      integer, intent(in)    :: min_obstype_used, max_obstype_used
      integer, intent(in)    :: dim1_obs, number_of_obs
      integer, intent(inout) :: obs(dim1_obs, number_of_obs)
      integer, intent(out)   :: split_box(4, vnprocA, vnprocB)
      integer, intent(out)   :: number_of_obs_per_box(vnprocA, vnprocB)
      real,    intent(out)   :: box_weight(vnprocA, vnprocB)
      END SUBROUTINE globe_split
