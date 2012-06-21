SUBROUTINE print_infl_obs(&
    &KOUT, i_grid_ptr, KVARNO,&
    &PLAT, PLON, PRESOL, PMODOR,&
    &PMSCAN, PMXHDF, PSNWPR, PW_ALL,&
    &KDEP_OBS, KDEP_OBS_len,&
    &PWEIGHT, PDIST,&
    &PVAR, PDEPAR, PALT, POBS)  

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT, i_grid_ptr, KVARNO, KDEP_OBS_len
INTEGER_M, intent(in) :: KDEP_OBS(:)
REAL_B,    intent(in) :: PLAT, PLON, PRESOL, PMODOR
REAL_B,    intent(in) :: PMSCAN, PMXHDF, PSNWPR, PW_ALL
REAL_B,    intent(in) :: PWEIGHT(:), PDIST(:)
REAL_B,    intent(in) :: PVAR(:), PDEPAR(:), PALT(:), POBS(:,:)
END SUBROUTINE print_infl_obs
