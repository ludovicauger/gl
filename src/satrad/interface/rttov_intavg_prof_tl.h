Interface
Subroutine rttov_intavg_prof_tl(  &
      & nprofiles,    &! in
      & kni,          &! in
      & kno,          &! in 
      & ProfIn,       &! in
      & ProfIn_tl,    &! in
      & ProfOut,      &! in
      & ProfOut_tl,   &! inout
      & errorstatus)   ! inout
  Use rttov_const, Only :   &
        & errorstatus_fatal,&
        & lgradp
  Use rttov_types, Only :&
       & profile_type   ,&
       & opdp_path_type
  Use parkind1, Only :jpim     ,jprb
  Use yomhook   ,Only :lhook,   dr_hook
      Implicit None
      Integer(Kind=jpim),    Intent(in)    :: nprofiles         ! number of variables
      Integer(Kind=jpim),    Intent(in)    :: kni, kno    ! number of levels
      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles)      ! atmospheric profiles
      Type(profile_type),    Intent(in)    :: ProfIn_tl(nprofiles)
      Type(profile_type),    Intent(in)    :: ProfOut(nprofiles)     ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfOut_tl(nprofiles)
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles) ! return code
End Subroutine
End Interface
