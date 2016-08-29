module rttov_ec_traj

use rttov_types, only: rttov_traj

implicit none

type (rttov_traj), allocatable, save :: traj(:), traj_tl(:), traj_ad(:)

end module rttov_ec_traj
