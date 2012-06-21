SUBROUTINE write_obsmap(&
    &log_io, &
    &obs, dim1_obs, max_number_of_obs,&
    &ddr)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)  :: log_io
INTEGER_M, intent(in)  :: dim1_obs, max_number_of_obs
INTEGER_M, intent(in)  :: obs(dim1_obs, max_number_of_obs)
REAL_B, intent(in)     :: ddr(:)
END SUBROUTINE write_obsmap
