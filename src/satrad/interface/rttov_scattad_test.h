INTERFACE
    subroutine rttov_scattad_test (kflevg, kproma, &
                 & nfrequencies, nchannels, nbtout, coef_rttov, coef_scatt, &
                 & lprofiles                      , & 
                 & lsprofiles                     , & 
                 & channels                       , & 
                 & frequencies                    , & 
                 & polarisations                  , & 
                 & emissivity_fw                  , &
				 & profiles_fw                    , &
				 & cld_profiles_fw)       

    Use rttov_const, only :   &
     &  errorstatus_fatal,    &
     &  errorstatus_success,  &
     &  fastem_sp           
       
    Use mod_cparam, only :   &
     &  q_mixratio_to_ppmv

    Use rttov_types, only :   &
     &  rttov_coef           ,&
     &  rttov_scatt_coef     ,&
     &  profile_type         ,&
     &  profile_cloud_type   ,&
     &  radiance_cloud_type 
     
     
!**** MODULES
    use yomlun     , only: nulout, nulerr      

!* KIND     
    use parkind1   , only: jpim, jprb
    use yomhook    , only: lhook,   dr_hook

    implicit none
  
    integer (kind=jpim), intent (in) :: kflevg, kproma, nfrequencies, nchannels, nbtout
    integer (kind=jpim), intent (in), dimension (nchannels,3)  :: polarisations
    integer (kind=jpim), intent (in), dimension (nfrequencies) :: channels    
    integer (kind=jpim), intent (in), dimension (nchannels)    :: frequencies    
    integer (kind=jpim), intent (in), dimension (nfrequencies) :: lprofiles    
    integer (kind=jpim), intent (in), dimension (nchannels)    :: lsprofiles    

    type (rttov_coef      ), intent (inout) :: coef_rttov        
    type (rttov_scatt_coef), intent (inout) :: coef_scatt  

    real (kind=jprb), dimension (nchannels),  Intent (inout) :: emissivity_fw 
    
    Type (profile_Type),        Intent (inout) :: profiles_fw     (kproma)  ! Atmospheric profiles
    Type (profile_cloud_Type),  Intent (inout) :: cld_profiles_fw (kproma)  ! Cloud profiles with NWP levels
  
    
End subroutine rttov_scattad_test
END INTERFACE
 
