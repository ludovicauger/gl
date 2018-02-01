module mwave_const       

use parkind1     , only: jpim, jprb
use rttov_types  , only: rttov_coefs,&
                         rttov_scatt_coef

implicit none

save

real    (kind=jprb), parameter :: fastem_land_coeff (5) = (/ 3.0_JPRB, 5.0_JPRB, 15.0_JPRB, 0.1_JPRB, 0.3_JPRB /)
real    (kind=jprb), parameter :: fastem_ocean          = 0.0_JPRB

! Used to find channels most closely resembling 19v/h and 37v/h 
real    (kind=jprb), parameter :: cwn_19 = 0.63_JPRB
real    (kind=jprb), parameter :: cwn_24 = 0.80_JPRB ! Intended to hit both 22 and 24 GHz channels
real    (kind=jprb), parameter :: cwn_37 = 1.23_JPRB
real    (kind=jprb), parameter :: cwn_50 = 1.66_JPRB ! 50.3 GHz 
real    (kind=jprb), parameter :: cwn_91 = 3.03_JPRB ! Intended to hit 85.5 and 91 GHz channels
real    (kind=jprb), parameter :: cwn_150 = 5.25_JPRB ! Intended to hit 150 - 165.5 GHz channels

real    (kind=jprb), parameter :: cwn_range = 0.03_JPRB
real    (kind=jprb), parameter :: cwn_range_relaxed = 0.1_JPRB
real    (kind=jprb), parameter :: cwn_range_very_relaxed = 0.3_JPRB

logical, parameter :: ll_adtest = .false.

type (rttov_coefs)     , target, allocatable :: coef_rttov(:) ! absorption   
type (rttov_scatt_coef), target, allocatable :: coef_scatt(:) ! scattering
   
   
end module mwave_const
