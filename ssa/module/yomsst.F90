module yomsst

#include "tsmbkind.h"

IMPLICIT NONE

LOGICAL lssmidata ! availabilty of ice ssmi data
LOGICAL lsstnmc   ! availabilty of nmc sst analysis
LOGICAL licenmc   ! availabilty of nmc ice analysis
LOGICAL lfgcheck1 ! enable first guess check
INTEGER_M nssmidates ! number of ssmi buffer files
INTEGER_M,parameter :: jpssmidates=5
INTEGER_M mssmidates(jpssmidates) !dates of ssmi data
INTEGER_M mssmisatid(jpssmidates) !which sat ids
INTEGER_M nmcgrid  ! grid of NMC sst analysis
INTEGER_M nmcdate  ! date of NMC SST analysis
REAL_B tmpice  !Sea freezing point temperature
REAL_B tmpcon  !Quality control treshold for ice(Nomura 1995)
REAL_B tmpeps  !Small value?
REAL_B rsmice  !Ice concentration treshold (SSMI)
REAL_B rsmissing  !Missing data indicator for coding and decoding
REAL_B rcimin  !Ice concentration threshold (IFS model)

end module yomsst
