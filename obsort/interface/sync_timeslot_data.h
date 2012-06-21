SUBROUTINE sync_timeslot_data(log_io, ddr_1)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in) :: log_io
REAL(KIND=JPRB),    intent(in) :: ddr_1(:)
END SUBROUTINE sync_timeslot_data
