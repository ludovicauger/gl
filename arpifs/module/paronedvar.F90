module paronedvar

use parkind1, only: jpim, jprb

implicit none

save

integer (kind=jpim), parameter :: n_max     = 20    ! max. number of 1d-var iterations
integer (kind=jpim), parameter :: nchan_obs =  7    ! SSM/I channels

real    (kind=jprb), parameter :: rr_limit  = 0.05_jprb               ! rr limit for fg
real    (kind=jprb), parameter :: dtb_limit = 40.0_jprb               ! tb37v-tb37h limit for obs
real    (kind=jprb), parameter :: rls_limit = 0.01_jprb               ! land-sea limit 
real    (kind=jprb), parameter :: sd_limit  = 10000.0_jprb            ! search distance limit 

integer (kind=jpim), parameter :: nch_obs (nchan_obs) = (/   0,   0,   1,   0,   0,   0,   0 /)
real    (kind=jprb), parameter :: std_obs (nchan_obs) = (/ 3.0_jprb, 6.0_jprb, 3.0_jprb, 3.0_jprb, 6.0_jprb, 3.0_jprb, 6.0_jprb /)
integer (kind=jpim), parameter :: n_mode  = 0

end module paronedvar
