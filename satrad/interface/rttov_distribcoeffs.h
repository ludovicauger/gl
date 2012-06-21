Interface
Subroutine rttov_distribcoeffs  (&
      & kmyproc,       &! id proc
      & kioproc,       &! proc for io
      & laerosol,      &!
      & lcloud,        &!
      & coef,          &! inout 
      & coef_scatt_ir, &! inout
      & optp)           ! inout
  Use rttov_const, Only :  gas_id_mixed, ngases_max
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
       & rttov_coef,          &
       & rttov_coef_scatt_ir, &
       & rttov_optpar_ir   
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Intent(in) :: kioproc  ! processor  dedicated for io
  Logical, Intent(in) :: laerosol  ! Switch for aerosol 
  Logical, Intent(in) :: lcloud    ! Switch for cloud
  Type( rttov_coef ), Intent (inout) :: coef   ! coefficients 
  Type( rttov_coef_scatt_ir),Intent (inout) :: coef_scatt_ir
  Type( rttov_optpar_ir),Intent (inout)     :: optp
End Subroutine
End Interface
