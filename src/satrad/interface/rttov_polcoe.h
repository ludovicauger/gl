Interface
SUBROUTINE rttov_polcoe(x,y,n,cof)
  Use parkind1, Only : jpim     ,jprb
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Implicit None
  Integer(Kind=jpim) :: n
  Real(Kind=jprb) :: cof(n),x(n),y(n)
End Subroutine
End Interface
