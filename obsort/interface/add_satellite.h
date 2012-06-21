SUBROUTINE add_satellite(&
    &log_io,&
    &rname,&
    &num_sat,&
    &sat_id, nsat)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)    :: log_io
REAL_B, intent(in)       :: rname(:)
INTEGER_M, intent(inout) :: num_sat
INTEGER_M, intent(inout) :: sat_id(:)
INTEGER_M, intent(inout) :: nsat(:)
END SUBROUTINE add_satellite
