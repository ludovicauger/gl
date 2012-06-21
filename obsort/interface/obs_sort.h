SUBROUTINE obs_sort(&
    &log_io,&
    &min_obstype_used, max_obstype_used,&
    &cmanobs,&
    &obs, dim1_obs, k_obs, max_number_of_obs,&
    &split_box, number_of_obs_per_box,&
    &box_weight)
#include "tsmbkind.h"

USE yomvirt, ONLY : vnprocA, vnprocB
USE yomstdin, ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io
INTEGER_M, intent(in)    :: min_obstype_used, max_obstype_used
INTEGER_M, intent(in)    :: dim1_obs, max_number_of_obs, k_obs
INTEGER_M, intent(in)    :: cmanobs
INTEGER_M, intent(inout) :: obs(dim1_obs, max_number_of_obs)
INTEGER_M, intent(out)   :: &
    &split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
INTEGER_M, intent(out)   ::&
    &number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL_B,    intent(out)   :: &
    &box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
END SUBROUTINE obs_sort
