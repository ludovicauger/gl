Interface
Subroutine rttov_transmit_9_solar( &
      & addaerosl,            &
      & addclouds,            &
      & nchannels,            &! in
      & nprofiles,            &! in
      & nlevels,              &! in
      & channels,             &! in
      & lprofiles,            &! in
      & profiles,             &! in    ! for solar switch 
      & aux,                  &! in
      & coef,                 &! in
      & raytracing  ,         &! in
      & ircld,                &! in
      & opdp_path,            &! out
      & odsun_layer,          & !out
      & odsun_singlelayer,    & !out
      & od_frac,              & !out
      & transmission,         &! out
      & transmission_scatt_ir_stream,& !out
      & tausun_ref,           & !out
      & tausun_ref_surf,      & !out
      & tausun_surf,          & !out
      & tausun_layer)           !out
  Use rttov_const, Only: &
        & sensor_id_mw   ,&
        & max_optical_depth  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :     &
        & rttov_coef         ,&
        & opdp_path_Type     ,&
        & transmission_Type  ,&
        & transmission_scatt_ir_type       ,   &
        & profile_aux        ,&
        & ircld_type         ,&
        & raytracing_type    ,&
        & profile_Type  
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Logical,             Intent(in)    :: addaerosl
  Logical,             Intent(in)    :: addclouds
  Integer(Kind=jpim),     Intent(in)    :: nchannels                               ! Number of output radiances
  Integer(Kind=jpim),     Intent(in)    :: nprofiles                               ! Number of profiles
  Integer(Kind=jpim),     Intent(in)    :: nlevels                                 ! Number of pressure levels
  Integer(Kind=jpim),     Intent(in)    :: channels(nchannels)                     ! Channel indices
  Integer(Kind=jpim),     Intent(in)    :: lprofiles(nchannels)                    ! Profiles indices
  Type(rttov_coef),       Intent(in)    :: coef                                    ! Coefficients
  Type(opdp_path_Type),Intent(inout) :: opdp_path
  Type(transmission_Type),Intent(inout) :: transmission               ! Transmittances and single-layer od
  type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream
  Type(profile_aux),      Intent(in)    :: aux( nprofiles )                        ! auxillary profiles informations
  Type(profile_Type),     Intent(in)    :: profiles(nprofiles)                     ! Atmospheric profiles
  Type(ircld_type)                      :: ircld
  Type(raytracing_type),intent(in)      :: raytracing
  Real(Kind=jprb),Intent(out) :: odsun_layer(nlevels,nchannels)        ! sat to layer optical depth
  Real(Kind=jprb),Intent(out) :: odsun_singlelayer(nlevels,nchannels)  ! sat to layer optical depth
  Real(Kind=jprb),Intent(out) :: od_frac(nchannels)
  Real(Kind=jprb),Intent(out) :: tausun_ref_surf(nchannels)                    ! sat to surface transmittance 
  Real(Kind=jprb),Intent(out) :: tausun_ref(nlevels,nchannels)                 ! sat to layer transmittance 
  Real(Kind=jprb),Intent(out) :: tausun_layer(nlevels,nchannels)           ! sat to layer transmittance
  Real(Kind=jprb),Intent(out) :: tausun_surf(nchannels)                    ! sat to surface transmittance 
End Subroutine
End Interface
