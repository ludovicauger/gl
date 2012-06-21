SUBROUTINE mapsort(log_io, info, retcode,&
    &bufr_in,  bufrfile_in,&
    &bufr_out, bufrfile_out,&
    &ddr_in,  cma_in,  cmafile_in,&
    &ddr_out, cma_out, cmafile_out)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM), intent(in)  :: log_io
INTEGER(KIND=JPIM), intent(out) :: info(:), retcode
INTEGER(KIND=JPIM),       intent(inout), optional, TARGET  :: bufr_in(:)
character*(*), intent(in),    optional  :: bufrfile_in(:)
INTEGER(KIND=JPIM),       intent(out),    optional, TARGET :: bufr_out(:)
character*(*), intent(inout),  optional :: bufrfile_out
REAL(KIND=JPRB),          intent(in), optional    :: ddr_in(:)
REAL(KIND=JPRB),          intent(inout), optional, TARGET :: cma_in(:)
character*(*), intent(in), optional    :: cmafile_in(:)
REAL(KIND=JPRB),          intent(out), optional   :: ddr_out(:)
REAL(KIND=JPRB),          intent(out), optional, TARGET   :: cma_out(:)
character*(*), intent(inout), optional :: cmafile_out
END SUBROUTINE mapsort
