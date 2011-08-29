Interface
Subroutine rttov_opdep_9_solar_tl( &
      & nchannels,                   &! in
      & nprofiles,                   &! in
      & nlevels,                     &! in
      & channels,                    &! in
      & lprofiles,                   &! in
      & profiles,                    &! in
      & predictors,                  &! in
      & predictors_tl,               &! in
      & aux,                         &! in
      & aux_tl,                      &! in
      & coef,                        &! in
      & opdp_path,                   &! inout
      & opdp_path_tl,                &! inout
      & opdpsun_ref)                     ! inout
  Use rttov_const, Only: &
        & sensor_id_mw    
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & predictors_Type,&
        & opdp_path_Type  ,&
        & profile_aux,    &
        & profile_Type  
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim),  Intent(in)    :: nchannels
  Integer(Kind=jpim),  Intent(in)    :: nprofiles
  Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),  Intent(in)    :: nlevels
  Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
  Type(predictors_Type), Intent(in)    :: predictors
  Type(predictors_Type), Intent(in)    :: predictors_tl
  Type(opdp_path_Type),  Intent(inout) :: opdp_path
  Type(opdp_path_Type),  Intent(inout) :: opdp_path_tl
  Type(rttov_coef)     , Intent(in)    :: coef
  Type(profile_aux)   ,  Intent(in)    :: aux( nprofiles )
  Type(profile_aux)   ,  Intent(in)    :: aux_tl( nprofiles )
  Type(profile_Type),    Intent(in)    :: profiles(nprofiles)
  Real(Kind=jprb), Intent(in) :: opdpsun_ref(nlevels,nchannels)
End Subroutine
End Interface
