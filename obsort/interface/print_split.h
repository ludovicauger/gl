SUBROUTINE print_split(log_io,&
    &message, timeslot,&
    &obs, dim1_obs, number_of_obs,&
    &split_box, number_of_obs_per_box,&
    &box_weight)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomvirt, only : vnprocA, vnprocB

IMPLICIT NONE

character,intent(in):: message*(*)
INTEGER(KIND=JPIM), intent(in) :: log_io,timeslot
INTEGER(KIND=JPIM), intent(in) :: dim1_obs, number_of_obs
INTEGER(KIND=JPIM), intent(in) :: obs(dim1_obs, number_of_obs)
INTEGER(KIND=JPIM), intent(in) :: split_box(4, vnprocA, vnprocB)
INTEGER(KIND=JPIM), intent(in) :: number_of_obs_per_box(vnprocA, vnprocB)
REAL(KIND=JPRB), intent(in)    :: box_weight(vnprocA, vnprocB)
END SUBROUTINE print_split
