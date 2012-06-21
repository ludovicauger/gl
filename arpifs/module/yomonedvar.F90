module yomonedvar
      
use parkind1  , only: jpim     , jprb
use paronedvar, only: nchan_obs, n_bias

implicit none

save

real (kind=jprb), allocatable:: rcor_t (:,:)         ! B for T
real (kind=jprb), allocatable:: rcor_q (:,:)         ! B for q
real (kind=jprb), allocatable:: rcor_r (:,:)         ! B for rh'

real    (kind=jprb) :: rlimit_rr                     ! rr limit for fg            [kg/m^2/s^1]
real    (kind=jprb) :: rlimit_dtb                    ! tb37v-tb37h limit for obs  [K]
real    (kind=jprb) :: rlimit_dep                    ! FG-departure check limit   [K]
real    (kind=jprb) :: rlimit_inc                    ! TCWV increment check limit []
real    (kind=jprb) :: rlimit_ls                     ! land-sea fraction limit    []
real    (kind=jprb) :: rlimit_lat                    ! upper sin(latitude) limit  []
real    (kind=jprb) :: rlimit_sd                     ! search distance limit      [m]

integer (kind=jpim) :: nobs_chan (nchan_obs)         ! flags for active channels
real    (kind=jprb) :: robs_err  (nchan_obs)         ! O+F
real    (kind=jprb) :: robs_bias (nchan_obs*n_bias)  ! bias correction coefficients
real    (kind=jprb) :: ran_err                       ! AN error fraction of BG error for TCWV

logical :: lerain_anerr, lerain_lintest, lerain_lev, lerain_lb

end module yomonedvar
