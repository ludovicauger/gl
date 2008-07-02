Interface
subroutine rttovscatt_test_one ( nchannels, coef_rttov, coef_scatt, &
                        & lprofiles                      ,  &
                        & channels                       ,  &
                        & frequencies                    ,  &
                        & emissivity, &
                        & use_totalice)        
Use mod_rttovscatt_test
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
Use rttov_const, only :   &
  & errorstatus_fatal,    &
  & errorstatus_success,  &
  & default_err_unit,     &
  & fastem_sp            ,&    
  & q_mixratio_to_ppmv 
Use rttov_types, only :   &
  & geometry_type        ,&
  & rttov_coef           ,&
  & rttov_scatt_coef     ,&
  & profile_type         ,&
  & profile_cloud_type   ,&
  & transmission_type    ,&
  & profile_scatt_aux    ,&
  & radiance_type   
Use parkind1, only: jpim  ,jprb
USE PARKIND1  ,ONLY : JPRB
    IMPLICIT NONE
integer (kind=jpim), intent (in) :: nchannels
real    (kind=jprb), intent (in)   , dimension (nchannels) :: emissivity 
integer (kind=jpim), intent (in)   , dimension (nchannels) :: channels    
integer (kind=jpim), intent (in)   , dimension (nchannels) :: frequencies      
integer (kind=jpim), intent (in)   , dimension (nchannels) :: lprofiles    
logical            , intent (in) :: use_totalice 
type (rttov_coef      ), intent (inout) :: coef_rttov        
type (rttov_scatt_coef), intent (inout) :: coef_scatt  
End Subroutine
End Interface
