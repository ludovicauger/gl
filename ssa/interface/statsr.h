SUBROUTINE STATSR(CD_NAME, PINCR, PTOL)

#include "tsmbkind.h"

IMPLICIT NONE

character*(*), intent(in)  :: CD_NAME
REAL_B, intent(in)           :: PINCR(:)
REAL_B, intent(in), OPTIONAL :: PTOL
END SUBROUTINE statsr
