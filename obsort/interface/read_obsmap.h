SUBROUTINE read_obsmap(&
    &log_io, retcode,&
    &obs)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)              :: log_io
INTEGER(KIND=JPIM), intent(out)             :: retcode
INTEGER(KIND=JPIM), intent(inout), optional :: obs(:,:)
END SUBROUTINE read_obsmap
