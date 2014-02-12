INTERFACE
SUBROUTINE sort_prepare_odb(log_io, LDtransform)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
IMPLICIT NONE
INTEGER(KIND=JPIM), intent(in) :: log_io
logical,   intent(in) :: LDtransform
END SUBROUTINE sort_prepare_odb
END INTERFACE
