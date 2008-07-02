Interface
Subroutine rttov_transmit_k( &
 & addaerosl,       &! in
 & addclouds,       &
 & nchannels,    &! in
 & nprofiles,    &! in
 & nlevels,      &! in
 & channels,     &! in
 & lprofiles,    &! in
 & aux,            &! in
 & aux_k,          &! inout
 & coef,           &! in
 & ircld,           &
 & opdp_path,       &! inout
 & opdp_path_k,      &! inout
 & od_layer,        &! in
 & transmission,   &! in
 & transmission_k  , &
 & transmission_scatt_ir_stream  ,&! in
 & transmission_scatt_ir_stream_k,&! inout
 & tau_ref,                         & ! in
 & tau_ref_surf,                    & ! in
 & tau_surf,                        & ! in
 & tau_layer)                         ! in
Use rttov_const, Only: &
 & sensor_id_hi   ,&
 & sensor_id_mw    
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
Use rttov_types, Only : &
 & rttov_coef     ,&
 & opdp_path_Type   ,&
 & transmission_Type  ,&
 & transmission_scatt_ir_type ,   &
 & profile_aux,    &
 & ircld_type
Use parkind1, Only : jpim     ,jprb
Implicit None
Logical,                 Intent(in)    :: addaerosl
Logical,                 Intent(in)    :: addclouds
Integer(Kind=jpim),      Intent(in)    :: nchannels
Integer(Kind=jpim),      Intent(in)    :: nprofiles
Integer(Kind=jpim),      Intent(in)    :: nlevels
Integer(Kind=jpim),      Intent(in)    :: channels(nchannels)
Integer(Kind=jpim),      Intent(in)    :: lprofiles(nchannels)
Type(rttov_coef)     ,   Intent(in)    :: coef
Type(profile_aux)   ,    Intent(in)    :: aux( nprofiles )
Type(profile_aux)   ,    Intent(inout) :: aux_k( nchannels )
Type(ircld_type)   ,     Intent(in)    :: ircld
Type(opdp_path_Type),    Intent(inout) :: opdp_path     ! path  optical depths
Type(opdp_path_Type),    Intent(inout) :: opdp_path_k
Type(transmission_Type), Intent(in)    :: transmission
Type(transmission_Type), Intent(inout) :: transmission_k
type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream
type(transmission_scatt_ir_type) , Intent(inout)  :: transmission_scatt_ir_stream_k
Real(Kind=jprb), Intent(in) :: tau_ref(nlevels,nchannels)
Real(Kind=jprb), Intent(in) :: tau_ref_surf(nchannels)
Real(Kind=jprb), Intent(in) :: od_layer(nlevels,nchannels)
Real(Kind=jprb), Intent(in) :: tau_surf(nchannels)
Real(Kind=jprb), Intent(in) :: tau_layer(nlevels,nchannels)
End Subroutine
End Interface
