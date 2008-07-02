Interface
Subroutine rttov_intext_prof( &
       & profile_in     ,  &! in
       & profile_out     )  ! inout 
  Use rttov_types, Only : &
        & profile_Type 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Type(profile_Type), Intent(in)    :: profile_in
  Type(profile_Type), Intent(inout) :: profile_out
End Subroutine
End Interface
