Interface
Subroutine rttov_distribcoef_scatt_ir  (&
      & kmyproc,       &! id proc
      & kioproc,       &! proc for io
      & coef_scatt_ir)  ! inout
  Use rttov_types, Only : &
       & rttov_coef_scatt_ir
  Use parkind1, Only : jpim     ,jprb
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Implicit None
  Integer(Kind=jpim), Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Intent(in) :: kioproc  ! processor  dedicated for io
  Type( rttov_coef_scatt_ir),Intent (inout) :: coef_scatt_ir
End Subroutine
End Interface
