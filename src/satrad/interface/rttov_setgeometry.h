Interface
Subroutine rttov_setgeometry( &
      & nprofiles,  &! in
      & profiles,   &! in
      & aux     ,   &! in, optional
      & coef,       &! in
      & angles,     &! out
      & raytracing  )! inout, optional
  Use rttov_const, Only :   &
        & deg2rad      ,&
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
  Integer(Kind=jpim),  Intent(in)  :: nprofiles
  Type(profile_Type),  Intent(in)  :: profiles(nprofiles)   ! profile
  Type(rttov_coef)  ,  Intent(in)  :: coef   ! coefficient
  Type(profile_aux) ,  Intent(in) ,     Optional :: aux(nprofiles) 
  Type(geometry_Type), Intent(out) :: angles(nprofiles) ! angles
  Type(raytracing_type),Intent(inout), Optional :: raytracing
End Subroutine
End Interface
