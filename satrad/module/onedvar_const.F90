module onedvar_const       

use parkind1     , only: jpim, jprb
use rttov_types  , only: rttov_coef, rttov_scatt_coef

implicit none

save

integer (kind=jpim), parameter :: msatellite_bufr  = 244      ! F-11
integer (kind=jpim), parameter :: msatellite_rttov = 14       ! F-14

real (kind=jprb), parameter :: zenangle  = 53.1_JPRB               ! SSM/I zenith angle
real (kind=jprb), parameter :: sh_2_mr   = 1.60771704_JPRB*1e+06   ! Conversion q-> mr 
real (kind=jprb), parameter :: rgp       = 8.314510_JPRB
real (kind=jprb), parameter :: rm        = 0.0289644_JPRB
real (kind=jprb), parameter :: rl        = 287.06_JPRB

real    (kind=jprb), parameter :: fastem_land_coeff (5) = (/ 3.0_JPRB, 5.0_JPRB, 15.0_JPRB, 0.1_JPRB, 0.3_JPRB /)
real    (kind=jprb), parameter :: fastem_ocean          = 0.0_JPRB

integer (kind=jpim), parameter :: nchan_obs = 7       
integer (kind=jpim), parameter :: n_bias    = 3       
integer (kind=jpim), parameter :: nch_obs (nchan_obs) = (/   0,   0,   1,   0,   0,   0,   0 /)
real    (kind=jprb), parameter :: coeff_bias (nchan_obs*n_bias) = (/ 1.0_JPRB, 0.0_JPRB, 0.0_JPRB, &
                                                                &    1.0_JPRB, 0.0_JPRB, 0.0_JPRB, &
                                                                &    1.0_JPRB, 0.0_JPRB, 0.0_JPRB, &
                                                                &    1.0_JPRB, 0.0_JPRB, 0.0_JPRB, &
                                                                &    1.0_JPRB, 0.0_JPRB, 0.0_JPRB, &
                                                                &    1.0_JPRB, 0.0_JPRB, 0.0_JPRB, &
                                                                &    1.0_JPRB, 0.0_JPRB, 0.0_JPRB /)

integer (kind=jpim), parameter :: instrument (3) = (/ 2, 15, 6 /)

integer (kind=jpim), parameter :: flag_mf = 1
integer (kind=jpim), parameter :: flag_nh = 1

integer (kind=jpim), parameter :: i_print = 0
integer (kind=jpim), parameter :: m_work  = 5

type (rttov_coef)      , target :: coef_rttov                           ! absorption (only one instrument)  
type (rttov_scatt_coef), target :: coef_scatt                           ! scattering
   
end module onedvar_const
