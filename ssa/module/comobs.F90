MODULE COMOBS


#include "tsmbkind.h"

IMPLICIT NONE


INTEGER_M :: numobs
INTEGER_M :: nlenddr
INTEGER_M :: nlencma
INTEGER_M :: nmaxreplen
INTEGER_M :: mobsfile_date
INTEGER_M :: mobsfile_time
INTEGER_M :: nraw_obs_original
INTEGER_M :: nraw_obs
INTEGER_M,target:: n_sdepth
INTEGER_M,target:: n_sfall
INTEGER_M,target:: n_t2m
INTEGER_M,target:: n_rh2m
REAL_B,allocatable,target:: obs_rawtable(:,:)
REAL_B,pointer:: obs_sdepth(:,:)
REAL_B,pointer:: obs_sfall(:,:)
REAL_B,pointer:: obs_t2m(:,:)
REAL_B,pointer:: obs_rh2m(:,:)

END MODULE COMOBS
