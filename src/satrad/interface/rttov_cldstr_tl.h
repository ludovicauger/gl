Interface
!     Compute the number of streams,the area coverage of each stream and
!     the cloud distribution in each stream.
      subroutine rttov_cldstr_tl(nprofiles,profiles,profiles_tl,coef,ircld,ircld_tl,addclouds)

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
      integer, intent(in) :: nprofiles

!       Array arguments with intent in:

      type(profile_type) , intent(in)  :: profiles(nprofiles)
      type(profile_type) , intent(in)  :: profiles_tl(nprofiles)
      type(rttov_coef   ), intent(in)  :: coef
      type(ircld_type)   , intent(inout)  :: ircld(nprofiles)
      type(ircld_type)   , intent(inout)  :: ircld_tl(nprofiles)


!     End of subroutine arguments

      END SUBROUTINE rttov_cldstr_tl 
End Interface
