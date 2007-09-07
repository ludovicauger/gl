  Interface
  subroutine mwave_rttov_ind (kproma, kchannels, coef_pointer, &
                            & nfrequencies, nchannels, nbtout, &
                            & lprofiles                      , & 
                            & lsprofiles                     , & 
                            & channels                       , & 
                            & frequencies                    , & 
                            & polarisations                  , & 
                            & emissivity)       



!* KIND     
  use parkind1   , only: jpim, jprb
  use yomhook    , only: lhook,   dr_hook   
    
  use mwave_const , only: coef_rttov 
    
  use rttov_types, only: rttov_coef   
        
  implicit none
    
!**** VARIABLES
!* IN/OUTPUT
  integer (kind=jpim), intent (in) :: kproma
  integer (kind=jpim), intent (in) :: kchannels (kproma)
  integer (kind=jpim), intent (in) :: nfrequencies, nchannels, nbtout

  type   (rttov_coef), intent (in) :: coef_pointer       

  real    (kind=jprb), intent (out) :: emissivity    (nchannels) 
  integer (kind=jpim), intent (out) :: polarisations (nchannels,3)
  integer (kind=jpim), intent (out) :: frequencies   (nchannels) 
  integer (kind=jpim), intent (out) :: channels      (nfrequencies)
  integer (kind=jpim), intent (out) :: lprofiles     (nfrequencies)
  integer (kind=jpim), intent (out) :: lsprofiles    (nchannels)
  
 end subroutine mwave_rttov_ind
 end Interface
