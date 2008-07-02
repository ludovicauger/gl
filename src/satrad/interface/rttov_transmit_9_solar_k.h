Interface
subroutine rttov_transmit_9_solar_k(   &
      & addaerosl,                       &! in
      & addclouds,                       &! in
      & nchannels,                       &! in
      & nprofiles,                       &! in
      & nlevels,                         &! in
      & channels,                        &! in
      & lprofiles,                       &! in
      & profiles,                        &! in
      & aux,                             &! in
      & aux_k,                           &! inout
      & coef,                            &! in
      & raytracing  ,                    &! in
      & raytracing_k  ,                  &! in
      & ircld,                           &!
      & opdp_path,                       &! in
      & opdp_path_k,                    &! in
      & odsun_layer,                     &! out
      & odsun_singlelayer,               &! out
      & od_frac,                         &! out
      & transmission,                    &! in
      & transmission_k,                  &
      & transmission_scatt_ir_stream,    &
      & transmission_scatt_ir_stream_k,  &! inout  
      & tausun_ref,                      &! in
      & tausun_ref_surf,                 &! in
      & tausun_layer,                    &! in
      & tausun_surf)                      ! in
  Use rttov_const, Only: &
        & sensor_id_mw    
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :             &
        & rttov_coef     ,             &
        & opdp_path_Type     ,         &
        & transmission_Type,           &
        & transmission_scatt_ir_type,  &
        & profile_aux,                 &
        & profile_type,                &
        & ircld_type,                  &
        & raytracing_type  
  Use parkind1, Only : jpim,jprb
  Implicit None
  Logical,                           Intent(in)    :: addaerosl
  Logical,                           Intent(in)    :: addclouds
  Integer(Kind=jpim),                Intent(in)    :: nchannels
  Integer(Kind=jpim),                Intent(in)    :: nprofiles
  Integer(Kind=jpim),                Intent(in)    :: nlevels
  Integer(Kind=jpim),                Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),                Intent(in)    :: lprofiles(nchannels)
  Type(rttov_coef),                  Intent(in)    :: coef
  Type(profile_aux),                 Intent(in)    :: aux( nprofiles )
  Type(profile_aux),                 Intent(inout) :: aux_k( nchannels )
  Type(profile_Type),                Intent(in)    :: profiles(nprofiles)
  Type(ircld_type),                  Intent(in)    :: ircld
  Type(opdp_path_Type),              Intent(inout) :: opdp_path
  Type(opdp_path_Type),              Intent(inout) :: opdp_path_k
  Type(transmission_Type),           Intent(in)    :: transmission
  Type(transmission_Type),           Intent(inout) :: transmission_k
  Type(raytracing_type),             intent(in)    :: raytracing
  Type(raytracing_type),             intent(inout) :: raytracing_k
  type(transmission_scatt_ir_type) , intent(inout) :: transmission_scatt_ir_stream
  type(transmission_scatt_ir_type) , intent(inout) :: transmission_scatt_ir_stream_k
  Real(Kind=jprb), Intent(in) :: odsun_layer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: odsun_singlelayer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: od_frac(nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_ref(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_ref_surf(nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_layer(nlevels,nchannels)
  Real(Kind=jprb), Intent(in) :: tausun_surf(nchannels)
End Subroutine
End Interface
