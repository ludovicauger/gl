Interface
      subroutine rttov_cldstr_tl(nprofiles,profiles,profiles_tl,coef,ircld,ircld_tl,addclouds)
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
      type(profile_type) , intent(in)  :: profiles(nprofiles)
      type(profile_type) , intent(in)  :: profiles_tl(nprofiles)
      type(rttov_coef   ), intent(in)  :: coef
      type(ircld_type)   , intent(inout)  :: ircld
      type(ircld_type)   , intent(inout)  :: ircld_tl
End Subroutine
End Interface
