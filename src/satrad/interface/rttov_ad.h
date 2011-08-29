Interface
Subroutine rttov_ad( &
       & errorstatus,     &! out
       & nprofiles,       &! in
       & nchannels,       &! in
       & channels,        &! in
       & lprofiles,       &! in
       & addinterp,       &! in
       & profiles,        &! in
       & profiles_ad,     &! inout  adjoint
       & coef,            &! in
       & coef_scatt_ir,   &! in
       & optp,            &! in
       & addsun,          &! in
       & addaerosl,       &! in
       & addclouds,       &! in
       & switchrad,       &! in
       & calcemis,        &! in
       & emissivity,      &! inout  direct model
       & emissivity_ad,   &! inout  adjoint
       & transmission,    &! inout  direct model
       & transmission_ad, &! inout  adjoint input
       & radiancedata,    &! inout  direct model   (input due to pointers alloc)
       & radiancedata_ad, &! inout  adjoint input  (output if converstion Bt -> rad)  
       & temp,            &
       & temp_ad ) 
  Use rttov_const, Only :       &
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
  Use rttov_types, Only :              &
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
  Integer(Kind=jpim),      Intent(in)    :: nprofiles                    ! Number of profiles
  Integer(Kind=jpim),      Intent(in)    :: nchannels                    ! Number of radiances computed (channels used * profiles)
  Integer(Kind=jpim),      Intent(in)    :: channels      (nchannels)
  Integer(Kind=jpim),      Intent(in)    :: lprofiles     (nchannels)
  Logical,                 Intent(in)    :: addsun
  Logical,                 Intent(in)    :: addaerosl
  Logical,                 Intent(in)    :: addclouds
  Logical,                 Intent(in)    :: addinterp  ! switch for User-Coef-User interpolations
  Logical,                 Intent(in)    :: switchrad  ! true if input is BT
  Type(profile_Type),      Intent(in)    :: profiles      (nprofiles)
  Type(profile_Type),      Intent(inout) :: profiles_ad   (nprofiles)
  Type(rttov_coef),        Intent(in)    :: coef
  Type(rttov_coef_scatt_ir), Intent(in)  :: coef_scatt_ir
  Type(rttov_optpar_ir),   Intent(in)    :: optp
  Logical,                 Intent(in)    :: calcemis      (nchannels)
  Integer(Kind=jpim),      Intent(out)   :: errorstatus   (nprofiles)
  Real(Kind=jprb),         Intent(inout) :: emissivity    (nchannels)
  Real(Kind=jprb),         Intent(inout) :: emissivity_ad (nchannels)
  Type(transmission_Type), Intent(inout) :: transmission    ! in because of meme allocation
  Type(transmission_Type), Intent(inout) :: transmission_ad ! in because of meme allocation
  Type(radiance_Type),     Intent(inout) :: radiancedata    ! in because of meme allocation
  Type(radiance_Type),     Intent(inout) :: radiancedata_ad ! in because of meme allocation
  Type(rttov_temp),  Intent(inout), Optional, Target :: temp, temp_ad
End Subroutine
End Interface
