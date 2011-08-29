Interface
!
Subroutine rttov_setpredictors_9_solar_k( &
     & nchannels,     &! in
     & nprofiles,     &! in
     & nlevels,       &! in
     & lprofiles,     &! in
     & prof,          &! in
     & prof_k,        &! inout   
     & coef,          &! in
     & predictors,    &! in
     & predictors_k,  &
     & raytracing,    &
     & raytracing_k ) ! inout 
  !
  Use rttov_const, Only :   &
      & gravity    ,&
      & sensor_id_mw 

  ! Imported Type Definitions:
  Use rttov_types, Only : &
      & rttov_coef     ,&
      & profile_Type   ,&
      & geometry_Type  ,&
      & predictors_Type,&
      & raytracing_type 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    Intent(in)    :: nchannels               ! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: nlevels                 ! Number of levels 
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)    ! Profiles indices

  Type(profile_Type),    Intent(in)     :: prof(nprofiles)
  Type(profile_Type),    Intent(inout)  :: prof_k(nchannels)
  Type(predictors_Type), Intent(in)     :: predictors(nprofiles)
  Type(predictors_Type), Intent(inout)  :: predictors_k(nchannels)
  Type(rttov_coef),      Intent(in)     :: coef
  Type(raytracing_type), Intent(in)     :: raytracing(nprofiles)
  Type(raytracing_type), Intent(inout)  :: raytracing_k(nchannels)

End Subroutine Rttov_setpredictors_9_solar_k 
End Interface
