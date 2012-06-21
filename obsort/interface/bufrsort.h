SUBROUTINE bufrsort(log_io, info, retcode,&
    &bufr_in,  bufrfile_in,&
    &bufr_out, bufrfile_out)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(out) :: info(:), retcode
INTEGER(KIND=JPIM),       intent(inout), optional, TARGET  :: bufr_in(:)
character*(*), intent(in),    optional  :: bufrfile_in(:)
INTEGER(KIND=JPIM),       intent(out),    optional, TARGET :: bufr_out(:)
character*(*), intent(inout),  optional :: bufrfile_out
END SUBROUTINE bufrsort
