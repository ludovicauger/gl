SUBROUTINE fg2obs(k_rejected, &
    &klandsea, kpdep, kplat,kplon,kpvar1,kpfguess,&
    &LD_update_orog, LD_reject,&
    &POBS, KLEN, PFIELD)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(out) :: k_rejected
REAL_B, intent(inout)  :: POBS(:,:)
INTEGER_M, intent(in)  :: KLEN, klandsea, kpdep,kplat,kplon,kpvar1,kpfguess
REAL_B, intent(in)     :: PFIELD(:)
logical, intent(in)  :: LD_update_orog, LD_reject
END SUBROUTINE fg2obs
