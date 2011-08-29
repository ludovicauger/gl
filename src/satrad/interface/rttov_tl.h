Interface
Subroutine rttov_tl(    &
      & errorstatus,       &! out
      & nprofiles,         &! in
      & nchannels,         &! in
      & channels,          &! in
      & lprofiles,         &! in
      & addinterp,         &! in
      & profiles,          &! in 
      & profiles_tl,       &! in 
      & coef,              &! in
      & coef_scatt_ir,     &! in
      & optp,              &! in
      & addsun,            &! in
      & addaerosl,         &! in
      & addclouds,         &! in
      & calcemis,          &! in
      & emissivity,        &! inout
      & emissivity_tl,     &! inout
      & transmission,      &! inout
      & transmission_tl,   &! inout
      & radiancedata,      &! inout
      & radiancedata_tl,   &! inout 
      & temp,              &! inout
      & temp_tl )   
  Use rttov_const, Only :   &
        & errorstatus_success ,&
        & errorstatus_warning ,&
        & errorstatus_fatal   ,&
        & max_optical_depth   ,&
        & sensor_id_mw        ,&
        & sensor_id_ir        ,&
        & sensor_id_hi        ,&
        & sensor_id_po        ,&
        & ncldtyp             ,&
        & ngases_max          ,&
        & apply_reg_limits
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :             &
        & rttov_coef                 ,&
        & rttov_coef_scatt_ir        ,&
        & transmission_scatt_ir_type ,&
        & rttov_optpar_ir            ,&
        & profile_Type               ,&
        & geometry_Type              ,&
        & predictors_Type            ,&
        & profile_aux                ,&
        & opdp_path_type             ,&
        & transmission_Type          ,&
        & radiance_Type              ,&
        & radiance_aux               ,&
        & raytracing_type            ,&
        & sunglint_type              ,&
        & ircld_type                 ,&
        & blob_type                  ,& 
        & rttov_temp    
  Use rttov_global, Only: &
        & verbose_checkinput_warnings
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim),        Intent(in)    :: nprofiles                    ! Number of profiles
  Integer(Kind=jpim),        Intent(in)    :: nchannels                    ! Number of radiances computed (channels used * profiles)
  Integer(Kind=jpim),        Intent(out)   :: errorstatus   (nprofiles)
  Integer(Kind=jpim),        Intent(in)    :: channels      (nchannels)
  Integer(Kind=jpim),        Intent(in)    :: lprofiles     (nchannels)
  Logical,                   Intent(in)    :: addsun
  Logical,                   Intent(in)    :: addaerosl
  Logical,                   Intent(in)    :: addclouds
  Logical,                   Intent(in)    :: addinterp                  ! switch for User-Coef-User interpolations
  Type(profile_Type),        Intent(in)    :: profiles      (nprofiles)
  Type(profile_Type),        Intent(inout) :: profiles_tl   (nprofiles)
  Type(rttov_coef),          Intent(in)    :: coef
  Type(rttov_coef_scatt_ir), Intent(in)    :: coef_scatt_ir
  Type(rttov_optpar_ir),     Intent(in)    :: optp
  Logical,                   Intent(in)    :: calcemis      (nchannels)
  Real(Kind=jprb),           Intent(inout) :: emissivity    (nchannels)
  Real(Kind=jprb),           Intent(inout) :: emissivity_tl (nchannels)
  Type(transmission_Type),   Intent(inout) :: transmission               ! in because of meme allocation
  Type(transmission_Type),   Intent(inout) :: transmission_tl            ! in because of meme allocation
  Type(radiance_Type),       Intent(inout) :: radiancedata               ! in because of meme allocation
  Type(radiance_Type),       Intent(inout) :: radiancedata_tl            ! in because of meme allocation
  Type(rttov_temp),          Intent(inout), Optional :: temp, temp_tl
End Subroutine
End Interface
