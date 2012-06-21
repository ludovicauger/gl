SUBROUTINE redundant_obs(k_rejected, POBS, KLEN)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(out) :: k_rejected
REAL_B, intent(inout)  :: POBS(:,:)
INTEGER_M, intent(in)  :: KLEN
END SUBROUTINE redundant_obs
