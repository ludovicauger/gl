SUBROUTINE ifs_write(&
    &log_io,&
    &min_obstype_used, max_obstype_used,&
    &obs, dim1_obs, max_number_of_obs,&
    &split_box, number_of_obs_per_box,&
    &box_weight)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomvirt, only   : vnprocA, vnprocB
USE YOMSTDIN , ONLY : NUM_TIME_SLOTS

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
INTEGER(KIND=JPIM), intent(in) :: min_obstype_used
INTEGER(KIND=JPIM), intent(in) :: max_obstype_used
INTEGER(KIND=JPIM), intent(in) :: dim1_obs, max_number_of_obs
INTEGER(KIND=JPIM), intent(in) :: obs(dim1_obs, max_number_of_obs)
INTEGER(KIND=JPIM), intent(in) :: &
    &split_box(4,vnprocA,vnprocB,NUM_TIME_SLOTS)
INTEGER(KIND=JPIM), intent(in) :: &
    &number_of_obs_per_box(vnprocA,vnprocB,NUM_TIME_SLOTS)
REAL(KIND=JPRB), intent(in)    ::&
    &box_weight(vnprocA,vnprocB,NUM_TIME_SLOTS)
END SUBROUTINE ifs_write
