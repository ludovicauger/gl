Interface
Subroutine rttov_writecoef  (&
       & errorstatus,   &! out
       & coef,          &! in
       & coef_scatt_ir, &! in
       & optp ,         &! in
       & file_id,       &! in
       & lbinary,       &! in Optional
       & aerosl,        &! in Optional
       & clouds         )! in Optional
  Use rttov_const, Only :   &
       & rttov_magic_string  ,&
       & rttov_magic_number  ,&
       & errorstatus_success ,&
       & errorstatus_fatal   ,&
       & errorstatus_info    ,&
       & gas_id_mixed        ,&
       & gas_id_watervapour  ,&
       & gas_id_ozone        ,&
       & gas_id_wvcont       ,&
       & gas_id_co2          ,&
       & gas_id_n2o          ,&
       & gas_id_co           ,&
       & gas_id_ch4          ,&
       & gas_name            ,&
       & gas_unit_name
  Use rttov_types, Only :  &
        & rttov_coef      ,&
        & rttov_optpar_ir ,&
        & rttov_coef_scatt_ir 
  Use parkind1, Only : jpim     ,jprb
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Implicit None
  Integer(Kind=jpim),        Intent (in) :: file_id      ! file logical unit number
  Type( rttov_coef ),        Intent (in) :: coef         ! coefficients
  Type(rttov_optpar_ir),     Intent (in) :: optp
  Type(rttov_coef_scatt_ir), Intent (in) :: coef_scatt_ir
  Logical, Optional, Intent (in) :: aerosl
  Logical, Optional, Intent (in) :: clouds
  Logical, Optional, Intent (in) :: lbinary      ! if binary file wanted
  Integer(Kind=jpim),            Intent (out) :: errorstatus  ! return code
  Logical :: section_present
End Subroutine
End Interface
