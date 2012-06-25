Interface
Subroutine rttov_intavg_chan(  &
      & nchannels,    &! in 
      & sun,          &! in
      & inctop,       &! in
      & kni,          &! in
      & kno,          &! in 
      & nprofiles,    &! in
      & lprofiles,    &! in
      & ProfIn,       &! in
      & ProfOut,      &! inout
      & OpdepIn,      &! in
      & OpdepOut,     &! inout
      & errorstatus)   ! inout
  Use rttov_const, Only :   &
        & errorstatus_fatal  
  Use rttov_types, Only :&
       & profile_type   ,&
       & opdp_path_type
  Use parkind1, Only :jpim     ,jprb
  Use yomhook   ,Only :lhook,   dr_hook
      Implicit None
      Integer(Kind=jpim),    Intent(in)    :: nchannels        ! number of variables
      Logical,               Intent(in)    :: sun(nchannels)   ! switch for solar beam
      Logical,               Intent(in)    :: inctop
      Integer(Kind=jpim),    Intent(in)    :: kni, kno    ! number of levels
      Integer(Kind=jpim),    Intent(in)    :: nprofiles
      Integer(Kind=jpim),    Intent(in)    :: lprofiles(nchannels)
      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles) ! atmospheric profiles
      Type(profile_type),    Intent(in)    :: ProfOut(nprofiles)! atmospheric profiles
      Type(opdp_path_type),  Intent(in)    :: OpdepIn     ! optical depths
      Type(opdp_path_type),  Intent(inout) :: OpdepOut    ! optical depths
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles) ! return code
End Subroutine
End Interface
