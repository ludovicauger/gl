SUBROUTINE globe_split(log_io,&
    &min_obstype_used, max_obstype_used,&
    &obs, dim1_obs, number_of_obs,&
    &split_box, number_of_obs_per_box, &
    &box_weight)
#include "tsmbkind.h"

USE yomvirt, only : vnprocA, vnprocB

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io
INTEGER_M, intent(in)    :: min_obstype_used, max_obstype_used
INTEGER_M, intent(in)    :: dim1_obs, number_of_obs
INTEGER_M, intent(inout) :: obs(dim1_obs, number_of_obs)
INTEGER_M, intent(out)   :: split_box(4, vnprocA, vnprocB)
INTEGER_M, intent(out)   :: number_of_obs_per_box(vnprocA, vnprocB)
REAL_B,    intent(out)   :: box_weight(vnprocA, vnprocB)
END SUBROUTINE globe_split
