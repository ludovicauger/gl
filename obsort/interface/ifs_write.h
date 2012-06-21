SUBROUTINE ifs_write(&
    &log_io,&
    &min_obstype_used, max_obstype_used,&
    &obs, dim1_obs, max_number_of_obs,&
    &split_box, number_of_obs_per_box,&
    &box_weight)
#include "tsmbkind.h"

USE yomvirt, only   : vnprocA, vnprocB
USE YOMSTDIN , ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER_M, intent(in) :: log_io
INTEGER_M, intent(in) :: min_obstype_used
INTEGER_M, intent(in) :: max_obstype_used
INTEGER_M, intent(in) :: dim1_obs, max_number_of_obs
INTEGER_M, intent(in) :: obs(dim1_obs, max_number_of_obs)
INTEGER_M, intent(in) :: &
    &split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
INTEGER_M, intent(in) :: &
    &number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL_B, intent(in)    ::&
    &box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
END SUBROUTINE ifs_write
