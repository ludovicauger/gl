Interface
!
Subroutine rttov_setpredictors_9_solar( &
     & prof,       &! in
     & geom,       &! in
     & coef,       &! in
     & aux,        &! in
     & predictors, &! out
     & raytracing ) ! out
 
  Use rttov_const, Only : &
       & gravity        ,&
       & sensor_id_mw   ,&
       & use_q2m

  Use rttov_types, Only : &
       & rttov_coef     ,&
       & profile_Type   ,&
       & geometry_Type  ,&
       & profile_aux    ,&
       & predictors_Type,&
       & raytracing_type 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  Type(profile_Type),    Intent(in)    :: prof       ! profile
  Type(rttov_coef),      Intent(in)    :: coef       ! coefficients
  Type(geometry_Type),   Intent(in)    :: geom       ! geometry
  Type(predictors_Type), Intent(inout) :: predictors ! predictors
  Type(profile_aux) ,    Intent(in)    :: aux        ! auxillary profiles info.
  Type(raytracing_type), Intent(inout) :: raytracing

End Subroutine rttov_setpredictors_9_solar
End Interface
