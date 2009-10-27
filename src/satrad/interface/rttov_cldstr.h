Interface
!      
Subroutine rttov_cldstr(nprofiles,profiles,coef,ircld,addcloud,nstreams)

!     Description:
!     To set up profile-dependent variables for subsequent
!     rt calculations by other subroutines of RTIASI.
!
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
      INTEGER, INTENT(IN) :: nprofiles 
      logical, INTENT(IN) :: addcloud 

!       Scalar arguments with intent out:
      INTEGER, INTENT(OUT) :: nstreams

!       Array arguments with intent in:

      TYPE(PROFILE_TYPE) , INTENT(IN)  :: PROFILES(NPROFILES)
      TYPE(RTTOV_COEF   ), INTENT(IN)  :: COEF
      TYPE(IRCLD_TYPE)   , INTENT(INOUT)  :: IRCLD(NPROFILES)

End subroutine rttov_cldstr
End Interface
