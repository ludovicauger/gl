SUBROUTINE vmatchup(&
    &log_io, info, retcode,&
    &CMAFILE_IN, CMAFILE_OUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(out) :: info(:), retcode
character(len=*), intent(in)   , optional :: cmafile_in(:)
character(len=*), intent(inout), optional :: cmafile_out
END SUBROUTINE vmatchup
