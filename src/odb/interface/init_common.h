INTERFACE
SUBROUTINE init_common(log_io, CDNAME)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)       :: log_io
character*(*), intent(in) :: CDNAME
END SUBROUTINE init_common
END INTERFACE
