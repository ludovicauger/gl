Interface
Subroutine rttov_setpredictors_7_tl( &
      & nprofiles,  &!
      & prof,        &! in
      & prof_tl,     &! in
      & geom,        &! in
      & coef,        &! in
      & aux,         &! in
      & predictors,  &! in
      & predictors_tl, &! inout
      & raytracing,   &
      & raytracing_tl ) ! inout  
  Use rttov_const, Only :   &
        & gravity        ,   &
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
  Integer(Kind=jpim),    Intent(in)  :: nprofiles
  Type(profile_Type),    Intent(in)  :: prof(nprofiles)
  Type(profile_Type),    Intent(in)  :: prof_tl(nprofiles)
  Type(rttov_coef),      Intent(in)  :: coef
  Type(geometry_Type),   Intent(in)  :: geom(nprofiles)
  Type(predictors_Type), Intent(in)  :: predictors
  Type(predictors_Type), Intent(inout) :: predictors_tl ! in because of mem allocation
  Type(raytracing_type), Intent(in)  :: raytracing
  Type(raytracing_type), Intent(in)  :: raytracing_tl
  Type(profile_aux) ,    Intent(in)    :: aux(nprofiles)           ! auxillary profiles info.
End Subroutine
End Interface
