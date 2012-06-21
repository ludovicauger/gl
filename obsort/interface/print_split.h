SUBROUTINE print_split(log_io,&
    &message, timeslot,&
    &obs, dim1_obs, number_of_obs,&
    &split_box, number_of_obs_per_box,&
    &box_weight)
#include "tsmbkind.h"

USE yomvirt, only : vnprocA, vnprocB

IMPLICIT NONE

character,intent(in):: message*(*)
INTEGER_M, intent(in) :: log_io,timeslot
INTEGER_M, intent(in) :: dim1_obs, number_of_obs
INTEGER_M, intent(in) :: obs(dim1_obs, number_of_obs)
INTEGER_M, intent(in) :: split_box(4, vnprocA, vnprocB)
INTEGER_M, intent(in) :: number_of_obs_per_box(vnprocA, vnprocB)
REAL_B, intent(in)    :: box_weight(vnprocA, vnprocB)
END SUBROUTINE print_split
