Interface
Subroutine rttov_dealloc_coef (errorstatus, coef, coef_scatt_ir,optp)
  Use rttov_const, Only :     &
         & sensor_id_mw        ,&
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,& 
        & rttov_optpar_ir ,&
        & rttov_coef_scatt_ir 
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Integer(Kind=jpim), Intent (out)   :: errorstatus    ! return code
  Type( rttov_coef ), Intent (inout) :: coef           ! coefficients
  Type(rttov_optpar_ir),  Intent (inout)      :: optp
  Type(rttov_coef_scatt_ir),   Intent (inout) :: coef_scatt_ir
End Subroutine
End Interface
