module rttov_ec_temp

use rttov_types, only: rttov_temp

implicit none

type (rttov_temp), save :: temp, temp_tl, temp_ad, temp_k
!$omp threadprivate(temp, temp_tl, temp_ad, temp_k)

end module rttov_ec_temp
