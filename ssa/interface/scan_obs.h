SUBROUTINE scan_obs(cdname, &
    &pfield,&
    &klandsea, kpdep,&
    &LD_update_orog, LD_reject)

#include "tsmbkind.h"

IMPLICIT NONE

character(len=*), intent(in) :: cdname
REAL_B,    intent(in), optional, TARGET :: pfield(:)
INTEGER_M, intent(in), optional :: klandsea, kpdep
logical, intent(in), optional :: LD_update_orog, LD_reject
END SUBROUTINE scan_obs
