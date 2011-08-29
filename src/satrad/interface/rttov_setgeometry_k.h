Interface
Subroutine rttov_setgeometry_k( &
      & nchannels,  &! in
      & nprofiles,  &! in
      & lprofiles,        &
      & profiles,   &! in
      & profiles_k,   &! in
      & aux     ,   &! in
      & coef,       &! in
      & angles,     &! out
      & raytracing,   &! in
      & raytracing_k ) ! inout  
  Use rttov_const, Only :   &
        & deg2rad    ,&
        & rt8_mode
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type   ,&
        & profile_aux    ,&
        & geometry_Type  ,&
        & raytracing_type  
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Integer(Kind=jpim),   Intent(in)    :: nchannels
  Integer(Kind=jpim),   Intent(in)    :: lprofiles(nchannels)
  Integer(Kind=jpim),   Intent(in)    :: nprofiles
  Type(profile_Type),   Intent(in)    :: profiles(nprofiles)   ! profile
  Type(profile_Type),   Intent(inout) :: profiles_k(nchannels)
  Type(rttov_coef)  ,   Intent(in)    :: coef   ! coefficient
  Type(profile_aux) ,   Intent(in)    :: aux(nprofiles) 
  Type(geometry_Type),  Intent(in)    :: angles(nprofiles) ! angles
  Type(raytracing_type),Intent(in)    :: raytracing
  Type(raytracing_type),Intent(inout) :: raytracing_k
End Subroutine
End Interface
