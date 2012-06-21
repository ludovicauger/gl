Interface
Subroutine rttov_intavg_prof_ad(  &
      & nprofiles,    &! in
      & kni,          &! in
      & kno,          &! in 
      & ProfIn,       &! in
      & ProfIn_ad,    &! inout
      & ProfOut,      &! inout
      & ProfOut_ad,   &! inout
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
      Type(profile_type),    Intent(inout) :: ProfIn_ad(nprofiles)
      Type(profile_type),    Intent(inout) :: ProfOut(nprofiles)     ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfOut_ad(nprofiles)
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles) ! return code
End Subroutine
End Interface
