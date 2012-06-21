      SUBROUTINE print_split(log_io,
     I     message, timeslot,
     I     obs, dim1_obs, number_of_obs,
     I     split_box, number_of_obs_per_box,
     I     box_weight)
      USE yomvirt, only : vnprocA, vnprocB
      implicit none
      character,intent(in):: message*(*)
      integer, intent(in) :: log_io,timeslot
      integer, intent(in) :: dim1_obs, number_of_obs
      integer, intent(in) :: obs(dim1_obs, number_of_obs)
      integer, intent(in) :: split_box(4, vnprocA, vnprocB)
      integer, intent(in) :: number_of_obs_per_box(vnprocA, vnprocB)
      real, intent(in)    :: box_weight(vnprocA, vnprocB)
      END SUBROUTINE print_split
