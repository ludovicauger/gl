Interface
Subroutine rttov_opdep_9_solar( &
      & nchannels,            &! in
      & nprofiles,            &! in
      & nlevels,              &! in
      & channels,             &! in
      & lprofiles,            &! in
      & profiles,             &! in    ! for solar switch 
      & predictors,           &! in
      & aux,                  &! in
      & coef,                 &! in
      & opdp_path,            &! inout
      & opdpsun_ref)           ! out
  Use rttov_const, Only: &
        & sensor_id_mw   ,&
        & max_optical_depth  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :    &
        & rttov_coef         ,&
        & predictors_Type    ,&
        & opdp_path_Type  ,&
        & profile_aux        ,&
        & profile_Type  
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim),     Intent(in)    :: nchannels                               ! Number of output radiances
  Integer(Kind=jpim),     Intent(in)    :: nprofiles                               ! Number of profiles
  Integer(Kind=jpim),     Intent(in)    :: nlevels                                 ! Number of pressure levels
  Integer(Kind=jpim),     Intent(in)    :: channels(nchannels)                     ! Channel indices
  Integer(Kind=jpim),     Intent(in)    :: lprofiles(nchannels)                    ! Profiles indices
  Type(predictors_Type),  Intent(in)    :: predictors                 ! Predictors
  Type(rttov_coef),       Intent(in)    :: coef                                    ! Coefficients
  Type(opdp_path_Type),   Intent(inout) :: opdp_path
  Type(profile_aux),      Intent(in)    :: aux( nprofiles )                        ! auxillary profiles informations
  Type(profile_Type),     Intent(in)    :: profiles(nprofiles)                     ! Atmospheric profiles
  Real(Kind=jprb),Intent(out)           :: opdpsun_ref(nlevels,nchannels)              ! layer optical depth 
End Subroutine
End Interface
