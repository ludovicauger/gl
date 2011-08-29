Interface
Subroutine rttov_intavg_chan_tl(  &
      & nchannels,    &! in 
      & sun,          &! in
      & inctop,       &! in
      & kni,          &! in
      & kno,          &! in 
      & nprofiles,    &! in
      & lprofiles,    &! in
      & ProfIn,       &! in
      & ProfOut,      &! in
      & ProfOut_tl,   &! in
      & OpdepIn,      &! in
      & OpdepIn_tl,   &! in
      & OpdepOut,     &! in
      & OpdepOut_tl,  &! inout
      & errorstatus)   ! inout
   Use rttov_const, Only :   &
        & errorstatus_fatal, &
        & lgradp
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
      Type(profile_type),    Intent(in)    :: ProfIn(nprofiles)      ! atmospheric profiles
      Type(profile_type),    Intent(in)    :: ProfOut(nprofiles)     ! atmospheric profiles
      Type(profile_type),    Intent(in)    :: ProfOut_tl(nprofiles)  ! TL of atmospheric profiles
      Type(opdp_path_type),  Intent(in)    :: OpdepIn     ! optical depths
      Type(opdp_path_type),  Intent(in)    :: OpdepIn_tl
      Type(opdp_path_type),  Intent(in)    :: OpdepOut    ! optical depths
      Type(opdp_path_type),  Intent(inout) :: OpdepOut_tl
      Integer(Kind=jpim),    Intent(inout) :: errorstatus(nprofiles)    ! error flag
End Subroutine
End Interface
