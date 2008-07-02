Interface
Subroutine rttov_initcoeffs  (&
       & errorstatus,   &! out
       & laerosol,      &! in
       & lcloud,        &! in
       & coef,          &! inout
       & coef_scatt_ir, &! inout
       & optp,          &! inout
       & knproc,        &! in Optional
       & kmyproc,       &! in Optional
       & kioproc        )! in Optional 
  Use rttov_const, Only :   &
        & sensor_id_mw        ,&
        & sensor_id_po        ,&
        & errorstatus_success ,&
        & errorstatus_fatal   ,&
        & gas_id_mixed        ,&
        & gas_id_watervapour  ,&
        & gas_id_ozone        ,&
        & gas_id_wvcont       ,&
        & gas_id_co2          ,&
        & gas_id_n2o          ,&
        & gas_id_co           ,&
        & gas_id_ch4          ,&
        & gas_unit_specconc   ,&
        & gas_unit_ppmv       ,&
        & earthradius         ,&
        & mwcldtp             ,&
        & pressure_top 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :      &
        & rttov_coef,          &
        & rttov_coef_scatt_ir, &
        & rttov_optpar_ir  
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Integer(Kind=jpim), Optional, Intent(in) :: knproc   ! number of procs
  Integer(Kind=jpim), Optional, Intent(in) :: kmyproc  ! logical processor id
  Integer(Kind=jpim), Optional, Intent(in) :: kioproc  ! procs dedicated for io
  Logical, Intent(in) :: laerosol  ! Switch for aerosol 
  Logical, Intent(in) :: lcloud    ! Switch for cloud
  Integer(Kind=jpim), Intent (out) :: errorstatus       ! return code
  Type( rttov_coef ), Intent (inout) :: coef   ! coefficients
  Type( rttov_coef_scatt_ir),Intent (inout) :: coef_scatt_ir
  Type( rttov_optpar_ir),Intent (inout)     :: optp
End Subroutine
End Interface
