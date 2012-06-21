SUBROUTINE CORWHD(PMSCAN, PDIST,&
    &KDEP_OBS_len, PWEIGHT)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B,    intent(in) :: PMSCAN, PDIST(:)
INTEGER_M, intent(in) :: KDEP_OBS_len
REAL_B, intent(out)   :: PWEIGHT(:)
END SUBROUTINE corwhd
