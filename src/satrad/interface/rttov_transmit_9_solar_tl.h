Interface
Subroutine rttov_transmit_9_solar_tl( &
      & addaerosl,                   &
      & addclouds,                   &
      & nchannels,                   &! in
      & nprofiles,                   &! in
      & nlevels,                     &! in
      & channels,                    &! in
      & lprofiles,                   &! in
      & profiles,                    &! in   ! for solar switch 
      & aux,                         &! in
      & aux_tl,                      &! in
      & coef,                        &! in
      & raytracing  ,                &! in
      & raytracing_tl  ,             &! in
      & ircld,                       &! in
      & opdp_path,                   &! in
      & opdp_path_tl,                &! in
      & odsun_layer,                 &! in
      & odsun_singlelayer,           &! in
      & od_frac,                     &! in
      & transmission,                &! in
      & transmission_tl ,            &! inout 
      & transmission_scatt_ir_stream,&
      & transmission_scatt_ir_stream_tl, &! inout
      & tausun_ref,                  &! in
      & tausun_ref_surf,             &! in
      & tausun_layer,                &! in
      & tausun_surf)                  ! in
  Use rttov_const, Only: &
        & sensor_id_mw    
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & opdp_path_Type     ,&
        & transmission_Type  ,&
        & transmission_scatt_ir_type       ,   &
        & profile_aux,    &
        & profile_Type,   &
        & ircld_type,     &
        & raytracing_type  
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Logical,                Intent(in)    :: addaerosl
  Logical,                Intent(in)    :: addclouds
  Integer(Kind=jpim),     Intent(in)    :: nchannels
  Integer(Kind=jpim),     Intent(in)    :: nprofiles
  Integer(Kind=jpim),     Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),     Intent(in)    :: nlevels
  Integer(Kind=jpim),     Intent(in)    :: lprofiles(nchannels)
  Type(rttov_coef),       Intent(in)    :: coef
  Type(profile_aux),      Intent(in)    :: aux( nprofiles )
  Type(profile_aux),      Intent(in)    :: aux_tl( nprofiles )
  Type(profile_Type),     Intent(in)    :: profiles(nprofiles)
  Type(ircld_type),       Intent(in)    :: ircld
  Type(opdp_path_Type),   Intent(inout) :: opdp_path
  Type(opdp_path_Type),   Intent(inout) :: opdp_path_tl
  Type(transmission_Type),Intent(in)    :: transmission
  Type(transmission_Type),Intent(inout) :: transmission_tl
  Type(raytracing_type),  Intent(in)    :: raytracing
  Type(raytracing_type),  Intent(in)    :: raytracing_tl
  type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream
  type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream_tl
  Real(Kind=jprb),        Intent(in)    :: odsun_layer(nlevels,nchannels)
  Real(Kind=jprb),        Intent(in)    :: odsun_singlelayer(nlevels,nchannels)
  Real(Kind=jprb),        Intent(in)    :: od_frac(nchannels)
  Real(Kind=jprb),        Intent(in)    :: tausun_ref_surf(nchannels)         ! sat to surface transmittance 
  Real(Kind=jprb),        Intent(in)    :: tausun_ref(nlevels,nchannels)      ! sat to layer transmittance 
  Real(Kind=jprb),        Intent(in)    :: tausun_layer(nlevels,nchannels)
  Real(Kind=jprb),        Intent(in)    :: tausun_surf(nchannels)
End Subroutine
End Interface
