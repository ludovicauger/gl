SUBROUTINE calc_trigs(PVAR, PTRIGS, KLEN)

#include "tsmbkind.h"

IMPLICIT NONE
REAL_B, intent(in)  :: PVAR(:,:)
REAL_B, intent(out) :: PTRIGS(:,:)
INTEGER_M, intent(in) :: KLEN
END SUBROUTINE calc_trigs
