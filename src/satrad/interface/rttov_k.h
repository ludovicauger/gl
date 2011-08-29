Interface
Subroutine rttov_k( &
      & errorstatus,    &! out
      & nprofiles,      &! in
      & nchannels,      &! in
      & channels,       &! in
      & lprofiles,      &! in
      & addinterp,      &! in
      & profiles,       &! in
      & profiles_k,     &! inout  K mat on profile variables
      & coef,           &! in
      & coef_scatt_ir,  &! in
      & optp,           &! in
      & addsun,         &! in
      & addaerosl,      &! in
      & addclouds,      &! in
      & switchrad,      &! in
      & calcemis,       &! in
      & emissivity,     &! inout  direct model
      & emissivity_k,   &! inout  K mat on surface emissivity
      & transmission,   &! inout  K model
      & transmission_k, &! inout  K input
      & radiancedata,   &! inout  direct model   (input due to pointers alloc)
      & radiance_k,     &! inout OPTIONAL K radiances 
      & temp,           &
      & temp_k     ) 
  Use rttov_const, Only :   &
        & errorstatus_success ,&
        & errorstatus_warning ,&
        & errorstatus_fatal   ,&
        & max_optical_depth   ,&
        & sensor_id_mw        ,&
        & sensor_id_ir        ,&
        & sensor_id_po        ,&
        & sensor_id_hi        ,& 
        & ncldtyp             ,&
        & ngases_max          ,&
        & apply_reg_limits
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :              &
        & rttov_coef,                  &
        & rttov_coef_scatt_ir,         &
        & transmission_scatt_ir_type,  &
        & rttov_optpar_ir,             &
        & profile_Type,                &
        & geometry_Type,               &
        & predictors_Type,             &
        & profile_aux,                 &
        & opdp_path_type,              &
        & transmission_Type,           &
        & radiance_Type,               &
        & radiance_aux,                &
        & raytracing_type,             &
        & sunglint_type,               &
        & ircld_type,                  &
        & blob_type,                   & 
        & rttov_temp 
  Use rttov_global, Only: &
        & verbose_checkinput_warnings
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim),        Intent(in)    :: nprofiles
  Integer(Kind=jpim),        Intent(in)    :: nchannels
  Integer(Kind=jpim),        Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),        Intent(in)    :: lprofiles(nchannels)
  Logical,                   Intent(in)    :: addsun
  Logical,                   Intent(in)    :: addaerosl
  Logical,                   Intent(in)    :: addclouds
  Logical,                   Intent(in)    :: addinterp  ! switch for User-Coef-User interpolations
  Logical,                   Intent(in)    :: switchrad  ! true if input is BT
  Type(profile_Type),        Intent(in)    :: profiles(nprofiles)
  Type(profile_Type),        Intent(inout) :: profiles_k(nchannels)
  Type(rttov_coef),          Intent(in)    :: coef
  Type(rttov_coef_scatt_ir), Intent(in)    :: coef_scatt_ir
  Type(rttov_optpar_ir),     Intent(in)    :: optp
  Logical,                   Intent(in)    :: calcemis(nchannels)
  Integer(Kind=jpim),        Intent(out)   :: errorstatus(nprofiles)
  Real(Kind=jprb),           Intent(inout) :: emissivity(nchannels)
  Real(Kind=jprb),           Intent(inout) :: emissivity_k(nchannels)
  Type(transmission_Type),   Intent(inout) :: transmission! in because of meme allocation
  Type(transmission_Type),   Intent(inout) :: transmission_k ! in because of meme allocation
  Type(radiance_Type),       Intent(inout) :: radiancedata! in because of meme allocation
  Type(radiance_Type),       Intent(inout), optional :: radiance_k
  Type(rttov_temp),          Intent(inout), optional :: temp, temp_k
End Subroutine
End Interface
