Interface
Subroutine rttov_transmit(       &
 & addaerosl,       &! in
 & addclouds,       &! in
 & nchannels,       &! in
 & nprofiles,       &! in
 & nlevels,         &! in
 & channels,        &! in
 & lprofiles,       &! in
 & aux,             &! in
 & coef,            &! in
 & ircld,           &! in
 & opdp_path,       &! out
 & od_layer,        &! out
 & transmission,    &! out
 & transmission_scatt_ir_stream, & ! out
 & tau_ref,         &! out  
 & tau_ref_surf,    &! out  
 & tau_surf,        &! out  
 & tau_layer)
Use rttov_const, Only: &
 & sensor_id_hi   ,&
 & sensor_id_mw   ,&
 & max_optical_depth ,& 
 & min_tau        ,   &
 & min_od
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
Use rttov_types, Only :            &
 & rttov_coef     ,            &
 & opdp_path_Type  ,        &
 & transmission_Type  ,        &
 & transmission_scatt_ir_type, &
 & profile_aux,                &
 & ircld_type,                 &
 & profile_Type  
Use parkind1, Only : jpim     ,jprb
Implicit None
Logical,             Intent(in)    :: addaerosl
Logical,             Intent(in)    :: addclouds
Integer(Kind=jpim),               Intent(in)    :: nchannels                  ! Number of output radiances
Integer(Kind=jpim),               Intent(in)    :: nprofiles                  ! Number of profiles
Integer(Kind=jpim),               Intent(in)    :: nlevels                    ! Number of pressure levels
Integer(Kind=jpim),               Intent(in)    :: channels(nchannels)     ! Channel indices
Integer(Kind=jpim),               Intent(in)    :: lprofiles(nchannels)    ! Profiles indices
Type(rttov_coef),                 Intent(in)    :: coef                       ! Coefficients
Type(opdp_path_Type),             Intent(inout) :: opdp_path 
Type(transmission_Type),          Intent(inout) :: transmission               ! Transmittances and single-layer od
type(transmission_scatt_ir_type) ,intent(inout) :: transmission_scatt_ir_stream
Type(profile_aux),                Intent(in)    :: aux( nprofiles )           ! auxillary profiles informations
Type(ircld_type)                                :: ircld
Real(Kind=jprb),Intent(out)   :: tau_ref(nlevels,nchannels)
Real(Kind=jprb),Intent(out)   :: tau_ref_surf(nchannels)
Real(Kind=jprb),Intent(out)   :: od_layer(nlevels,nchannels)      ! sat to layer optical depth
Real(Kind=jprb),Intent(out)   :: tau_layer(nlevels,nchannels)     ! sat to layer transmittance
Real(Kind=jprb),Intent(out)   :: tau_surf(nchannels)              ! sat to surfacetransmittance 
End Subroutine
End Interface
