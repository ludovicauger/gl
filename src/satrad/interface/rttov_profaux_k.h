Interface
Subroutine rttov_profaux_k( &
      & addclouds,     &! in
      & nchannels,     &! in
      & nprofiles,     &! in
      & lprofiles,     &! in
      & profiles,      &! in
      & profiles_k,    &! inout
      & coef,          &! in
      & aux_prof,      &! in
      & aux_prof_k   )  ! inout 
  Use rttov_const, Only : &
        & sensor_id_mw,     &! sensor id number for MW
        & sensor_id_po,     &! sensor id number for polarimetric
        & dcoeff,           &! debye coefficients 
        & lgradp 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type   ,&
        & profile_aux 
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Logical,               Intent(in)    :: addclouds
  Integer(Kind=jpim),    Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)    ! Profiles indices
  Type(profile_Type),    Target, Intent(in)     :: profiles(nprofiles)
  Type(profile_Type),    Target, Intent(inout)  :: profiles_k(nchannels)
  Type(profile_aux),     Target, Intent(in)     :: aux_prof(nprofiles)
  Type(profile_aux),     Target, Intent(inout)  :: aux_prof_k(nchannels)
  Type(rttov_coef),              Intent(in)     :: coef
End Subroutine
End Interface
