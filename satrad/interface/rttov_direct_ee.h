Interface
Subroutine rttov_direct_ee( &
      & errorstatus,     &! out
      & nprofiles,       &! in
      & nchannels,       &! in
      & channels,        &! in
      & lprofiles,       &! in
      & addinterp,       &! in
      & profiles,        &! in 
      & coef,            &! in
      & coef_scatt_ir,   &
      & optp,            &
      & addsun,          &! in
      & addaerosl,       &! in
      & addclouds,       &! in
      & calcemis,        &! in
      & emissivity,      &! inout
      & transmission,    &! inout
      & radiancedata,    &! inout 
      & temp )    
  Use rttov_const, Only :     &
        & errorstatus_success ,&
        & errorstatus_warning ,&
        & errorstatus_fatal   ,&
        & gas_id_n2o          ,&
        & gas_id_co2          ,&
        & gas_id_ch4          ,&
        & gas_id_co           ,&
        & max_optical_depth   ,&
        & sensor_id_mw        ,&
        & sensor_id_ir        ,&
        & sensor_id_hi        ,&         
        & sensor_id_po        ,&
        & ncldtyp             ,&
        & ngases_max

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :            &
        & rttov_coef                 ,&
        & rttov_coef_scatt_ir        ,&
        & transmission_scatt_ir_type ,&
        & rttov_optpar_ir            ,&
        & profile_Type               ,&
        & geometry_Type              ,&
        & predictors_Type            ,&
        & profile_aux                ,&
        & opdp_path_type             ,&
        & transmission_type          ,&
        & radiance_Type              ,&
        & radiance_aux               ,&
        & raytracing_type            ,&
        & sunglint_type              ,&
        & ircld_type                 ,&
        & blob_type                  ,&
        & rttov_temp

  Use rttov_global, Only: &
        & verbose_checkinput_warnings

  Use parkind1, Only : jpim,jprb
  Implicit None

  Integer(Kind=jpim),       Intent(in)    :: nprofiles                    ! Number of profiles
  Integer(Kind=jpim),       Intent(in)    :: nchannels                    ! Number of radiances computed (channels used * profiles)
  Integer(Kind=jpim),       Intent(in)    :: channels       (nchannels)   ! Channel indices
  Integer(Kind=jpim),       Intent(in)    :: lprofiles      (nchannels)   ! Profiles indices
  Logical,                  Intent(in)    :: addsun
  Logical,                  Intent(in)    :: addaerosl                    ! switch for aerosol computations
  Logical,                  Intent(in)    :: addclouds                    ! switch for  cloud computations
  Logical,                  Intent(in)    :: addinterp                    ! switch for User-Coef-User interpolations

  Type(profile_Type),       Intent(in)    :: profiles       (nprofiles)     ! Atmospheric profiles (supplied on User levels)
  Type(rttov_coef),         Intent(in)    :: coef                         ! RT Coefficients
  Type(rttov_coef_scatt_ir),Intent(in)    :: coef_scatt_ir                ! subrtn opdpscattir  
  Type(rttov_optpar_ir),    Intent(in)    :: optp                         ! subrtn opdpscattir

  Logical,                  Intent(in)    :: calcemis       (nchannels)   ! switch for emmissivity calc.
  Real(Kind=jprb),          Intent(inout) :: emissivity     (nchannels)   ! surface emmissivity

  Type(transmission_type),  Intent(inout) :: transmission                 ! transmittances and singlelayer optical depths (on User levels)
  Type(radiance_Type),      Intent(inout) :: radiancedata                 ! radiances (mw/cm-1/ster/sq.m) and degK

  Integer(Kind=jpim),       Intent(out)   :: errorstatus    (nprofiles)   ! return flag
  Type(rttov_temp),  Intent(inout), Optional, Target :: temp

End Subroutine
End Interface
