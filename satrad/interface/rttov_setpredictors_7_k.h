Interface
Subroutine rttov_setpredictors_7_k( &
      & nchannels,     &! in
      & nprofiles,     &! in
      & nlevels,       &! in
      & angles,        &! in
      & lprofiles,     &! in
      & profiles,      &! in
      & profiles_k,    &! inout
      & coef,          &! in
      & aux_prof,      &! in
      & predictors,    &! in
      & predictors_k,  &! inout
      & raytracing,    &!
      & raytracing_k ) ! inout 
  Use rttov_const, Only :   &
      & gravity      ,&
      & sensor_id_mw ,&
      & use_q2m 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
    & rttov_coef     ,&
    & profile_Type   ,&
    & geometry_Type  ,&
    & profile_aux    ,&
    & predictors_Type,&
    & raytracing_type  
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Integer(Kind=jpim),    Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: nlevels                 ! Number of levels 
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)    ! Profiles indices
  Type(profile_Type), Target,   Intent(in)     :: profiles(nprofiles)
  Type(profile_Type), Target,   Intent(inout)  :: profiles_k(nchannels)
  Type(geometry_Type),Target,   Intent(in)     :: angles(nprofiles)
  Type(predictors_Type),Target, Intent(in)     :: predictors
  Type(predictors_Type),Target, Intent(inout)  :: predictors_k
  Type(raytracing_type),Target, Intent(in)     :: raytracing
  Type(raytracing_type),Target, Intent(inout)  :: raytracing_k
  Type(profile_aux) ,  Target,  Intent(in)     :: aux_prof(nprofiles)    ! auxillary profiles info.
  Type(rttov_coef),    Intent(in)    :: coef
End Subroutine
End Interface
