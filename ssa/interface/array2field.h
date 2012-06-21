SUBROUTINE array2field(KOUT, cd_name, pfield)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in)       :: KOUT
character*(*), intent(in) :: cd_name
REAL_B, intent(out)         :: pfield(:)
END SUBROUTINE array2field
