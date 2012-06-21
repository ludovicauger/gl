SUBROUTINE globe_split(log_io,&
    &min_obstype_used, max_obstype_used,&
    &obs, dim1_obs, number_of_obs,&
    &split_box, number_of_obs_per_box, &
    &box_weight)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE yomvirt, only : vnprocA, vnprocB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)    :: log_io
INTEGER(KIND=JPIM), intent(in)    :: min_obstype_used, max_obstype_used
INTEGER(KIND=JPIM), intent(in)    :: dim1_obs, number_of_obs
INTEGER(KIND=JPIM), intent(inout) :: obs(dim1_obs, number_of_obs)
INTEGER(KIND=JPIM), intent(out)   :: split_box(4, vnprocA, vnprocB)
INTEGER(KIND=JPIM), intent(out)   :: number_of_obs_per_box(vnprocA, vnprocB)
REAL(KIND=JPRB),    intent(out)   :: box_weight(vnprocA, vnprocB)
END SUBROUTINE globe_split
