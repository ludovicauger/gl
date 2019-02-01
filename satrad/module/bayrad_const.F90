module bayrad_const       

use parkind1     , only: jpim, jprb
use rttov_types  , only: rttov_coefs,&
                         rttov_scatt_coef

implicit none

save

real    (kind=jprb), parameter :: fastem_land_coeff (5) = (/ 3.0_JPRB, 5.0_JPRB, 15.0_JPRB, 0.1_JPRB, 0.3_JPRB /)
real    (kind=jprb), parameter :: fastem_ocean          = 0.0_JPRB

INTEGER (KIND=JPIM)            :: INBSATSENS = 0_JPIM ! Nb sensor requiring Bayrad inv
INTEGER (KIND=JPIM)            :: IMAXPART   = 1_JPIM ! Max nb particles shapes asked

type (rttov_coefs)     , target, allocatable :: coef_rttov(:) ! absorption   
type (rttov_scatt_coef), target, allocatable :: coef_scatt(:) ! scattering

type (rttov_scatt_coef), target, allocatable :: coef_scatt_multi(:,:) ! multi-particles scattering

   
end module bayrad_const
