Interface
Subroutine rttov_setpredictors_8_ad( &
     & nprofiles,  &!in
     & prof,        &! in
     & prof_ad,     &! inout
     & geom,        &! in
     & coef,        &! in
     & aux,        &! in
     & predictors,  &! in
     & predictors_ad,  &! inout
     & raytracing,    &
     & raytracing_ad ) ! inout 
  Use rttov_const, Only :   &
      & gravity       ,&
      & sensor_id_mw  ,&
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
  Integer(Kind=jpim),    intent(in)    :: nprofiles
  Type(profile_Type),    Intent(in)     :: prof(nprofiles)
  Type(profile_Type),    Intent(inout)  :: prof_ad(nprofiles)
  Type(rttov_coef),      Intent(in)     :: coef
  Type(geometry_Type),   Intent(in)     :: geom(nprofiles)
  Type(predictors_Type), Intent(in)     :: predictors
  Type(predictors_Type), Intent(inout)  :: predictors_ad
  Type(raytracing_type), Intent(in)     :: raytracing
  Type(raytracing_type), Intent(inout)  :: raytracing_ad
  Type(profile_aux) ,    Intent(in)     :: aux(nprofiles)        ! auxillary profiles info.
End Subroutine
End Interface
