Interface
!     Set up aerosols optical parameters for a climatological profile   
      subroutine rttov_cldstr_k(nprofiles,    &
                                & nchannels,    &
                                & lprofiles,    &
                                & profiles  ,   &
                                & profiles_k,   &
                                & coef,         &
                                & ircld,        &
                                & ircld_k,      &
                                & addclouds) 

!     Module used:

      Use rttov_const, only :   &
        & treshold,               &
        & ncldtyp 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      Use rttov_types, Only :   &
!     Imported Type Definitions:
      & rttov_coef           ,   &
      & profile_Type         ,   &
      & ircld_type 

      Use parkind1   , Only :   &
!     Imported parameters:
     & jpim,jprb 

      IMPLICIT NONE

!       Scalar arguments with intent in:
      logical, intent(in) :: addclouds 
      integer(kind=jpim), intent(in) :: nprofiles
      integer(kind=jpim), intent(in) :: nchannels
      integer(kind=jpim), intent(in) :: lprofiles(nchannels)

!       Array arguments with intent in:

      type(profile_type) , intent(in)  :: profiles(nprofiles)
      type(profile_type) , intent(inout)  :: profiles_k(nchannels)
      type(rttov_coef   ), intent(in)  :: coef
      type(ircld_type)   , intent(inout)  :: ircld(nprofiles)
      type(ircld_type)   , intent(inout)  :: ircld_k(nchannels)

!     End of subroutine arguments
      end subroutine rttov_cldstr_k
End Interface
