SUBROUTINE OIINC(KOUT, kgrid_ptr,&
    &PTRIG, kdim, &
    &KDEP_OBS, KDEP_OBS_len, &
    &PDEPAR, PDIST, PINC)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: kdim, KOUT, kgrid_ptr
REAL_B, intent(in)    :: PTRIG(:,:)
REAL_B, intent(in)    :: PDEPAR(:), PDIST(:)
INTEGER_M, intent(in) :: KDEP_OBS(:), KDEP_OBS_len
REAL_B, intent(out)   :: PINC
END SUBROUTINE oiinc
