Interface
Subroutine rttov_opdep_9_ad(        &
      & nchannels,      &! in
      & nprofiles,      &! in
      & nlevels,        &! in
      & channels,       &! in
      & lprofiles,      &! in
      & predictors,     &! in
      & predictors_ad,  &! inout
      & aux,            &! in
      & aux_ad,         &! inout
      & coef,           &! in
      & opdp_path,      &! inout
      & opdp_path_ad,   &! inout
      & opdp_ref)        ! inout
  Use rttov_const, Only: &
        & sensor_id_mw    
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :                & 
        & rttov_coef     ,               &
        & predictors_Type,               &
        & opdp_path_Type  ,              &
        & profile_aux
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim),    Intent(in)    :: nchannels
  Integer(Kind=jpim),    Intent(in)    :: nprofiles
  Integer(Kind=jpim),    Intent(in)    :: nlevels
  Integer(Kind=jpim),    Intent(in)    :: channels(nchannels)
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)
  Type(predictors_Type), Intent(in)    :: predictors
  Type(predictors_Type), Intent(inout) :: predictors_ad
  Type(rttov_coef)     , Intent(in)    :: coef
  Type(profile_aux)   ,  Intent(in)    :: aux( nprofiles )
  Type(profile_aux)   ,  Intent(inout) :: aux_ad( nprofiles )
  Type(opdp_path_Type),  Intent(inout) :: opdp_path          ! optical depths
  Type(opdp_path_Type),  Intent(inout) :: opdp_path_ad            
  Real(Kind=jprb),       Intent(in)    :: opdp_ref(nlevels,nchannels)
End Subroutine
End Interface
