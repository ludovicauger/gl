module parsmos

use parkind1, only: jpim, jprb

implicit none

save

integer (kind=jpim), parameter :: npol_max = 2             ! number of pols monitored
real    (kind=jprb), parameter :: rlimit_sd = 10000.0_JPRB !  Grid point to obs maximum distance


end module parsmos
