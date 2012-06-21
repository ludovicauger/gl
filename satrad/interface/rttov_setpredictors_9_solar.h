Interface
Subroutine rttov_setpredictors_9_solar( &
     & nprofiles,  &!in
      & prof,       &! in
      & geom,       &! in
      & coef,       &! in
      & predictors, &
      & raytracing ) ! out  
  Use rttov_const, Only :   &
       & gravity        ,&
       & sensor_id_mw  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
       & rttov_coef     ,&
       & profile_Type   ,&
       & geometry_Type  ,&
       & predictors_Type,&
       & raytracing_type  
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Integer(Kind=jpim),    intent(in)    :: nprofiles
  Type(profile_Type),    Intent(in)    :: prof(nprofiles)       ! profile
  Type(rttov_coef),      Intent(in)    :: coef       ! coefficients
  Type(geometry_Type),   Intent(in)    :: geom(nprofiles)       ! geometry
  Type(predictors_Type), Intent(inout) :: predictors ! predictors
  Type(raytracing_Type), Intent(inout) :: raytracing ! 
End Subroutine
End Interface
