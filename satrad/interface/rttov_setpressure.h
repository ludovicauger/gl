Interface
  subroutine rttov_setpressure (p_sfc, p, ph)
  Use parkind1, Only : jpim     ,jprb
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  implicit none
  Integer (Kind=jpim), parameter :: nlev = 60
  Integer (Kind=jpim)            :: ilev
  Real (Kind=jprb) :: p_sfc
  Real (Kind=jprb) :: vah (nlev+1), vbh (nlev+1)
  Real (Kind=jprb) :: p   (nlev)  , ph  (nlev+1)
End Subroutine
End Interface
