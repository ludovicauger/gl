Interface
      subroutine rttov_cldstr_k(nprofiles,    &
                                & nchannels,    &
                                & lprofiles,    &
                                & profiles  ,   &
                                & profiles_k,   &
                                & coef,         &
                                & ircld,        &
                                & ircld_k,      &
                                & addclouds) 
      Use rttov_const, only :   &
        & ncldtyp 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      Use rttov_types, Only :   &
      & rttov_coef           ,   &
      & profile_Type         ,   &
      & ircld_type 
      Use parkind1   , Only :   &
     & jpim,jprb 
USE PARKIND1  ,ONLY : JPRB
      IMPLICIT NONE
      logical, intent(in) :: addclouds 
      integer(kind=jpim), intent(in) :: nprofiles
      integer(kind=jpim), intent(in) :: nchannels
      integer(kind=jpim), intent(in) :: lprofiles(nchannels)
      type(profile_type) , intent(in)  :: profiles(nprofiles)
      type(profile_type) , intent(inout)  :: profiles_k(nchannels)
      type(rttov_coef   ), intent(in)  :: coef
      type(ircld_type)   , intent(inout)  :: ircld
      type(ircld_type)   , intent(inout)  :: ircld_k
End Subroutine
End Interface
