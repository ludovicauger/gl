SUBROUTINE OISET(KDEP_OBS, PDIST, KDEP_OBS_len, ksetmax)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B, intent(inout)    :: PDIST(:)
INTEGER_M, intent(inout) :: KDEP_OBS(:), KDEP_OBS_len
INTEGER_M, intent(in)    :: ksetmax
END SUBROUTINE oiset
