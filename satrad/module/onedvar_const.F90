module onedvar_const       

use parkind1     , only: jpim, jprb

implicit none

save

real    (kind=jprb), parameter :: fastem_land_coeff (5) = (/ 3.0_JPRB, 5.0_JPRB, 15.0_JPRB, 0.1_JPRB, 0.3_JPRB /)
real    (kind=jprb), parameter :: fastem_ocean          = 0.0_JPRB

end module onedvar_const
