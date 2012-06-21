SUBROUTINE print_rawobs(KOUT, cdname, POBS)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT
character*(*), intent(in) :: cdname
REAL_B, intent(in), optional, TARGET :: POBS(:,:)
END SUBROUTINE print_rawobs
