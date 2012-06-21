SUBROUTINE mapsort(log_io, info, retcode,&
    &bufr_in,  bufrfile_in,&
    &bufr_out, bufrfile_out,&
    &ddr_in,  cma_in,  cmafile_in,&
    &ddr_out, cma_out, cmafile_out)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(out) :: info(:), retcode
INTEGER_M,       intent(inout), optional, TARGET  :: bufr_in(:)
character*(*), intent(in),    optional  :: bufrfile_in(:)
INTEGER_M,       intent(out),    optional, TARGET :: bufr_out(:)
character*(*), intent(inout),  optional :: bufrfile_out
REAL_B,          intent(in), optional    :: ddr_in(:)
REAL_B,          intent(inout), optional, TARGET :: cma_in(:)
character*(*), intent(in), optional    :: cmafile_in(:)
REAL_B,          intent(out), optional   :: ddr_out(:)
REAL_B,          intent(out), optional, TARGET   :: cma_out(:)
character*(*), intent(inout), optional :: cmafile_out
END SUBROUTINE mapsort
