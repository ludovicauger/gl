INTERFACE
SUBROUTINE ref_time(iodate, iotime, reftime)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: iodate  ! Date in format YYYYMMDD
INTEGER(KIND=JPIM), intent(in)  :: iotime  ! Time in format HHMMSS
INTEGER(KIND=JPIM), intent(out) :: reftime ! Reference time since NREFYYYYMMDD in minutes
END SUBROUTINE ref_time
END INTERFACE
