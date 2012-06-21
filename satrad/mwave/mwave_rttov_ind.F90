  subroutine mwave_rttov_ind (kproma, kchannels, coef_pointer, &
                            & nfrequencies, nchannels, nbtout, &
                            & lprofiles                      , & 
                            & lsprofiles                     , & 
                            & channels                       , & 
                            & frequencies                    , & 
                            & polarisations                  , & 
                            & emissivity)       



!**** Set indices for channels, frequencies, polarizations used in RTTOV-SCATT 
!     4D-Var in clouds/precipitation for microwave radiances 

!     P. Bauer   ECMWF    May 2005

!     1. Set up indices for profiles/channels
!     2. Set up indices for frequencies

!     MWAVE_RTTOV_IND is called from MWAVE_OBSOP_RTTOV(_TL)(_AD)

!     Modifications:
!

!* KIND     
  use parkind1   , only: jpim, jprb
  use yomhook    , only: lhook,   dr_hook   
    
  use mwave_const , only: coef_rttov 
    
  use rttov_types, only: rttov_coef   
        
  implicit none
    
!**** VARIABLES
!* IN/OUTPUT
  integer (kind=jpim), intent (in) :: kproma
  integer (kind=jpim), intent (in) :: nfrequencies, nchannels, nbtout

  integer (kind=jpim), intent (in) :: kchannels (kproma)
  
  type   (rttov_coef), intent (in) :: coef_pointer       

  real    (kind=jprb), intent (out) :: emissivity    (nchannels) 
  integer (kind=jpim), intent (out) :: polarisations (nchannels,3)
  integer (kind=jpim), intent (out) :: frequencies   (nchannels) 
  integer (kind=jpim), intent (out) :: channels      (nfrequencies)
  integer (kind=jpim), intent (out) :: lprofiles     (nfrequencies)
  integer (kind=jpim), intent (out) :: lsprofiles    (nchannels)

!* OTHER                      
  real (kind=jprb) :: surfem (nchannels)
  real (kind=jprb) :: zhook_handle

!* INTERFACES
#include "rttov_setupindex.h"
!#include "rttov_scatt_setupindex.h"

  if (lhook) call dr_hook ('MWAVE_RTTOV_IND',0,zhook_handle)
     
  surfem (:) = 0.0_JPRB
     
!* Set up RTTOV indices
  call rttov_setupindex (kchannels    , & 
                       & kproma       , & 
                       & nfrequencies , & 
                       & nchannels    , &
                       & nbtout       , & 
                       & coef_pointer , & 
                       & surfem       , & 
                       & lprofiles    , & 
                       & channels     , & 
                       & polarisations, & 
                       & emissivity)      
     
!* Set up remaining indices
  call rttov_scatt_setupindex (kproma      , &
                             & kchannels   , & 
			     & coef_pointer, &
			     & nchannels   , &
                             & lsprofiles  , & 
                             & frequencies)   
			         
  if (lhook) call dr_hook ('MWAVE_RTTOV_IND',1,zhook_handle)  
  
  end subroutine mwave_rttov_ind
