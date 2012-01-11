module rttov_ec_traj

use rttov_types, only: rttov_traj

implicit none

type (rttov_traj), save :: traj, traj_tl, traj_ad, traj_k
!$omp threadprivate(traj, traj_tl, traj_ad, traj_k)

end module rttov_ec_traj
