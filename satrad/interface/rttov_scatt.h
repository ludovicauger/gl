Interface
Subroutine rttov_scatt(   &
      & errorstatus,       &! out
      & nlevels,           &! in
      & nchannels,         &! in
      & nprofiles,         &! in
      & channels,          &! in
      & frequencies,       &! in
      & lprofiles,         &! in
      & profiles,          &! in
      & cld_profiles,      &! in
      & coef_rttov,        &! in
      & coef_scatt,        &! in
      & calcemiss,         &! in
      & emissivity_in,     &! inout
      & radiance,          &! inout 
      & cfrac,             &! out, optional 
      & lnewcld,           &! in, optional
      & lusercfrac)         ! in, optional
  USE YOMHOOK, ONLY: LHOOK , DR_HOOK
  Use rttov_const, Only :   &
        & sensor_id_mw        ,&
        & errorstatus_success ,&
        & errorstatus_fatal   ,&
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
  Logical,             Intent (in)  :: calcemiss     (nchannels)  ! Switch for emmissivity calculation
  Real    (Kind=jprb), Intent (in)  :: emissivity_in (nchannels)  ! Surface emmissivity 
  Type (profile_Type),        Intent (in)    :: profiles     (nprofiles)  
  Type (rttov_coef),          Intent (in)    :: coef_rttov               ! RTTOV Coefficients
  Type (rttov_scatt_coef),    Intent (in)    :: coef_scatt               ! RTTOV_SCATT Coefficients
  Type (profile_cloud_Type),  Intent (in)    :: cld_profiles (nprofiles) ! Cloud profiles 
  Type (radiance_Type),       Intent (inout) :: radiance                 ! Radiances
  Real (Kind=jprb), optional, Intent (out)  :: cfrac (nprofiles)  ! Cloud fraction (diagnostic)
  Logical, optional, Intent(in)   :: lnewcld ! Switch on revised cloud/rain treatment
  Logical, optional, Intent(in)   :: lusercfrac ! Take av. cloud fraction from that supplied
End Subroutine
End Interface
