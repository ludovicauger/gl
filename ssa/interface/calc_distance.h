SUBROUTINE calc_distance(PTRIG, pscan,&
    &PCOSLAT, PSINLAT, PCOSLON, PSINLON,&
    &KSOUTH, KNORTH,&
    &K_GRID_LSMASK, K_OBS_LSMASK, LD_ignore_lsmask,&
    &KDEP_OBS, PDIST,&
    &KDEP_OBS_len)

#include "tsmbkind.h"

IMPLICIT NONE

REAL_B, intent(in)     :: PTRIG(:,:)
INTEGER_M, intent(in)  :: KSOUTH, KNORTH
REAL_B, intent(in)     :: pscan
REAL_B, intent(in)     :: PCOSLAT, PSINLAT
REAL_B, intent(in)     :: PCOSLON, PSINLON
REAL_B, intent(out)    :: PDIST(:)
logical, intent(in)  :: LD_ignore_lsmask
INTEGER_M, intent(in)  :: K_GRID_LSMASK, K_OBS_LSMASK(:)
INTEGER_M, intent(out) :: KDEP_OBS(:), KDEP_OBS_len
END SUBROUTINE calc_distance
