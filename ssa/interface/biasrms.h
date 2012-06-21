SUBROUTINE biasrms(POBS, KLEN, PFIELD, &
    &pbias, pstdev, prms, &
    &pmindep, pmaxdep,&
    &pminfg, pmaxfg,&
    &pmedian,&
    &kobs)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B, intent(inout)  :: POBS(:,:)
INTEGER_M, intent(in)  :: KLEN
REAL_B, intent(in)     :: PFIELD(:)
REAL_B, intent(out)    :: pbias, pstdev, prms
REAL_B, intent(out)    :: pmindep, pmaxdep
REAL_B, intent(out)    :: pminfg, pmaxfg
REAL_B, intent(out)    :: pmedian
INTEGER_M, intent(out) :: kobs
END SUBROUTINE biasrms
