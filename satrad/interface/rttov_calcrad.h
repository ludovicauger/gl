Interface
Subroutine rttov_calcrad( &
      & addcosmic,      &! in
      & nchannels,      &! in
      & nprofiles,      &! in
      & channels,       &! in
      & lprofiles,      &! in
      & profiles,       &! in
      & coeffs,         &! in
      & rad_cosmic,     &! out
      & rad_skin,       &! out
      & rad_surfair,    &! out
      & rad_layer      ) ! out 
  Use rttov_const, Only: &
        & tcosmic 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type 
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Integer(Kind=jpim), Intent(in)   :: nprofiles   ! number of profiles
  Type(profile_Type), Intent(in) ,Target   :: profiles(nprofiles)! profiles
  Type(rttov_coef),   Intent(in)   :: coeffs   ! coefficients (Planck)
  Integer(Kind=jpim), Intent(in)   :: nchannels  ! Number of processed radiances
  Integer(Kind=jpim), Intent(in)   :: channels(nchannels)  ! Array of channel indices.
  Integer(Kind=jpim), Intent(in)   :: lprofiles(nchannels) ! Array of profile indices.
  Logical,            Intent(in)   :: addcosmic            ! switch for adding cosmic background
  Real(Kind=jprb), Intent(out) :: rad_cosmic(nchannels)  ! cosmic background radiance
  Real(Kind=jprb), Intent(out) :: rad_skin(nchannels)    ! surface skin radiance
  Real(Kind=jprb), Intent(out) :: rad_surfair(nchannels) ! 2m air radiance
  Real(Kind=jprb), Intent(out) :: rad_layer( profiles(1)%nlevels , nchannels ) ! layer radiances
End Subroutine
End Interface
