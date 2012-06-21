SUBROUTINE read_namelist(log_io, nml_in, whatlist)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)       :: log_io, nml_in
character*(*), intent(in) :: whatlist
END SUBROUTINE read_namelist
