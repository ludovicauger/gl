Interface
Subroutine rttov_calcrad_ad( &
      & nchannels,       &! in
      & nprofiles,       &! in
      & channels,        &! in
      & lprofiles,       &! in
      & profiles,        &! in
      & profiles_ad,     &! inout
      & coeffs,          &! in
      & rad_skin,        &! in
      & rad_surfair,     &! in
      & rad_layer,       &! in
      & rad_skin_ad,     &! in
      & rad_surfair_ad,  &! in
      & rad_layer_ad    ) ! in 
  Use rttov_types, only : &
     & rttov_coef     ,&
     & profile_type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles)
  Type(profile_Type),  Intent(inout) ,Target   :: profiles_ad(nprofiles)
  Type(rttov_coef),    Intent(in)    :: coeffs
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_skin(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_surfair(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_layer( profiles(1)%nlevels , nchannels )
  Real(Kind=jprb),    Intent(in) :: rad_skin_ad(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_surfair_ad(nchannels)
  Real(Kind=jprb),    Intent(in) :: rad_layer_ad( profiles(1)%nlevels , nchannels )
End Subroutine
End Interface
