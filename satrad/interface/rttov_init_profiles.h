Interface
Subroutine rttov_init_profiles( nprofiles, profiles )
  Use parkind1
  Use rttov_types
  Implicit None
  Integer(Kind=jpim),   Intent(in)    :: nprofiles 
  Type(profile_Type),   Intent(inout) :: profiles(nprofiles)
End Subroutine
End Interface
