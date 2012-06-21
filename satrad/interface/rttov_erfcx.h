Interface
      FUNCTION RTTOV_ERFCX(X)
      Use parkind1   , Only :   &
     & jpim,jprb  
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      IMPLICIT NONE
      REAL (Kind=jprb)   ,INTENT(IN) :: X         ! Interpolation argument.
End Function
End Interface
