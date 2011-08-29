Interface
Subroutine rttov_setup (&
       & errorstatus,      &! out
       & Err_unit,         &! in
       & verbosity_level,  &! in
       & ninst,            &! in
       & aerosl,           &
       & clouds,           &
       & coef,             &! out
       & coef_scatt_ir,    &! out
       & optp,             &
       & instrument,       &! in
       & channels         ) ! in Optional 
  Use rttov_const, Only :   &
        & errorstatus_fatal 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef,           &
        & rttov_coef_scatt_ir,  &
        & rttov_optpar_ir 
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Logical           , Intent (in) :: aerosl
  Logical           , Intent (in) :: clouds
  Integer(Kind=jpim), Intent (in) :: Err_Unit        ! Logical error unit (<0 for default)
  Integer(Kind=jpim), Intent (in) :: verbosity_level ! (<0 for default)
  Integer(Kind=jpim), Intent (in) :: ninst           ! number of RTTOV ids / instruments  requested
  Integer(Kind=jpim), Intent (in) :: instrument(:,:) ! Instrument triplet
  Integer(Kind=jpim), Optional, Intent (in) :: channels(:,:)   ! list of channels to extract (channels,msat)
  Integer(Kind=jpim),            Intent (out) :: errorstatus(ninst) ! return code
  Type( rttov_coef ), Intent (out) :: coef(ninst)        ! coefficients
  Type( rttov_coef_scatt_ir ), Intent (out) :: coef_scatt_ir(ninst)
  Type( rttov_optpar_ir), Intent (out)      :: optp(ninst)
End Subroutine
End Interface
