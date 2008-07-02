Interface
      Subroutine rttov_cldstr(nprofiles,profiles,coef,ircld,addcloud,nstreams)
      Use rttov_const, only :   &
        & cldstr_threshold,     &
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
      INTEGER(kind=jpim), INTENT(IN) :: nprofiles 
      logical, INTENT(IN) :: addcloud 
      INTEGER(kind=jpim), INTENT(OUT) :: nstreams
      TYPE(PROFILE_TYPE) , INTENT(IN)  :: PROFILES(NPROFILES)
      TYPE(RTTOV_COEF   ), INTENT(IN)  :: COEF
      TYPE(IRCLD_TYPE)   , INTENT(INOUT)  :: IRCLD
End Subroutine
End Interface
