Interface
Subroutine rttov_setpredictors_7(&
      & nprofiles,  &!
      & prof,       &! in
      & geom,       &! in
      & coef,       &! in
      & aux,        &! in
      & predictors, &! out
      & raytracing ) ! out 
  Use rttov_const, Only :   &
        & gravity        ,&
        & sensor_id_mw   , &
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
  Integer(Kind=jpim),    Intent(in)    :: nprofiles
  Type(profile_Type),    Intent(in)    :: prof(nprofiles)       ! profile
  Type(rttov_coef),      Intent(in)    :: coef       ! coefficients
  Type(geometry_Type),   Intent(in)    :: geom(nprofiles)       ! geometry
  Type(predictors_Type), Intent(inout) :: predictors ! predictors
  Type(profile_aux) ,    Intent(in)    :: aux(nprofiles)        ! auxillary profiles info.
  Type(raytracing_type), Intent(inout) :: raytracing
End Subroutine
End Interface
