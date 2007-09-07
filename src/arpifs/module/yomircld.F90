module yommwave
      
use parkind1, only: jpim     , jprb
use parmwave

implicit none

save

real    (kind=jprb) :: rlimit_sd                             ! obs-grid search distance limit  [m]
real    (kind=jprb) :: rlimit_dtb                            ! tb37v-tb37h limit for obs       [K]
real    (kind=jprb) :: rlimit_lat                            ! upper sin(latitude) limit       []
real    (kind=jprb) :: rlimit_sf                             ! snow fraction limit             []

integer (kind=jpim) :: nchan_active (nchan_ssmi)             ! flags for active channels
real    (kind=jprb) :: robs_err     (nchan_ssmi)             ! O+F

logical             :: lemwave_active
logical             :: ldmwave_test

end module yommwave
