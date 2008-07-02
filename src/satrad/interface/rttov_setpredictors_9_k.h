Interface
Subroutine rttov_setpredictors_9_k( &
      & nchannels,     &! in
      & nprofiles,     &! in
      & nlevels,       &! in
      & angles,        &! in
      & lprofiles,     &! in
      & prof,        &! in
      & prof_k,      &! inout
      & coef,        &! in
      & predictors,  &! in
      & predictors_k,&
      & raytracing,  &
      & raytracing_k ) ! inout  
  Use rttov_const, Only :   &
       & gravity    ,&
       & sensor_id_mw  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
       & rttov_coef     ,&
       & profile_Type   ,&
       & geometry_Type  ,&
       & predictors_Type,&
       & raytracing_type  
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim),    Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: nlevels                 ! Number of levels 
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)    ! Profiles indices
  Type(profile_Type),    Intent(in)     :: prof(nprofiles)
  Type(profile_Type),    Intent(inout)  :: prof_k(nchannels)
  Type(geometry_Type),   Intent(in)     :: angles(nprofiles)
  Type(predictors_Type), Intent(in)     :: predictors
  Type(predictors_Type), Intent(inout)  :: predictors_k
  Type(raytracing_type), Intent(in)     :: raytracing
  Type(raytracing_type), Intent(inout)  :: raytracing_k
  Type(rttov_coef),      Intent(in)     :: coef
End Subroutine
End Interface
