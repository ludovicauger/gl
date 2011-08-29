Interface
Subroutine rttov_intavg_prof_k(  &
      & nchannels,    &! in
      & nprofiles,    &! in
      & lprofiles,    &! in
      & kni,          &! in
      & kno,          &! in 
      & ProfIn,       &! in
      & ProfIn_k,     &! inout
      & ProfOut,      &! inout
      & ProfOut_k,    &! inout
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
      Integer(Kind=jpim),    Intent(in)    :: nchannels        ! number of variables
      Integer(Kind=jpim),    Intent(in)    :: nprofiles
      Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)
      Integer(Kind=jpim),    Intent(in)    :: kni, kno    ! number of levels
      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles)      ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfIn_k(nchannels)
      Type(profile_type),    Intent(inout) :: ProfOut(nprofiles)     ! atmospheric profiles
      Type(profile_type),    Intent(inout) :: ProfOut_k(nchannels)
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles) ! return code
End Subroutine
End Interface
