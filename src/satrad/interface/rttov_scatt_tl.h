Interface
Subroutine rttov_scatt_tl( &
     & errorstatus,        &! out
     & nlevels,            &! in
     & nchannels,          &! in
     & nprofiles,          &! in
     & channels,           &! in
     & frequencies,        &! in
     & lprofiles,          &! in
     & profiles,           &! in  
     & cld_profiles,       &! in
     & coef_rttov,         &! in
     & coef_scatt,         &! in
     & calcemiss,          &! in
     & emissivity_in,      &! in
     & profiles_tl,        &! inout
     & cld_profiles_tl,    &! in
     & emissivity_in_tl,   &! in
     & radiance,           &! inout
     & radiance_tl,        &! inout 
     & lnewcld,            &! in, optional
     & lusercfrac)          ! in, optional
  USE YOMHOOK, ONLY: LHOOK , DR_HOOK
  Use rttov_const, Only :   &
       & errorstatus_success ,&
       & errorstatus_fatal, &
       & sensor_id_mw     , &
       & ccthres
  Use rttov_types, Only :    &
       & rttov_coef           ,&
       & rttov_scatt_coef     ,&
       & rttov_coef_scatt_ir  ,&
       & rttov_optpar_ir      ,&
       & geometry_Type        ,&
       & profile_Type         ,&
       & profile_cloud_Type   ,&
       & profile_scatt_aux    ,&
       & transmission_Type    ,&
       & radiance_Type        
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer (Kind=jpim), Intent (in)  :: nlevels ! Number of levels
  Integer (Kind=jpim), Intent (in)  :: nprofiles  ! Number of profiles
  Integer (Kind=jpim), Intent (in)  :: nchannels  ! Number of channels*profiles=radiances
  Integer (Kind=jpim), Intent (in)  :: channels    (nchannels) ! Channel indices
  Integer (Kind=jpim), Intent (in)  :: frequencies (nchannels) ! Frequency indices
  Integer (Kind=jpim), Intent (in)  :: lprofiles   (nchannels) ! Profile indices
  Integer (Kind=jpim), Intent (out) :: errorstatus (nprofiles) ! Error return flag
  Logical,             Intent (in)  :: calcemiss        (nchannels)         ! Switch for emmissivity calculation
  Real    (Kind=jprb), Intent (in)  :: emissivity_in    (nchannels)         ! Surface emmissivity 
  Real    (Kind=jprb), Intent (in)  :: emissivity_in_tl (nchannels)         ! Surface emmissivity 
  Type (profile_Type),        Intent (in)    :: profiles        (nprofiles) ! Atmospheric profiles
  Type (profile_Type),        Intent (inout) :: profiles_tl     (nprofiles)    
  Type (rttov_coef),          Intent (in)    :: coef_rttov                  ! RTTOV Coefficients
  Type (rttov_scatt_coef),    Intent (in)    :: coef_scatt                  ! RTTOV_SCATT Coefficients
  Type (profile_cloud_Type),  Intent (in)    :: cld_profiles    (nprofiles) ! Cloud profiles 
  Type (profile_cloud_Type),  Intent (in)    :: cld_profiles_tl (nprofiles)   
  Type (radiance_Type),       Intent (inout) :: radiance                    ! Radiances
  Type (radiance_Type),       Intent (inout) :: radiance_tl          
  Logical, optional, Intent(in)   :: lnewcld ! Switch on revised cloud/rain treatment
  Logical, optional, Intent(in)   :: lusercfrac ! Take cloud fraction from supplied cfrac
End Subroutine
End Interface
