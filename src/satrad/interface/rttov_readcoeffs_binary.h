Interface
Subroutine rttov_readcoeffs_binary  (&
       & errorstatus,   &! out
       & coef,          &! inout
       & coef_scatt_ir, &! inout
       & optp ,         &! inout
       & file_lu,       &! in
       & channels,      &! in Optional
       & aerosl,        &! in Optional
       & clouds         )! in Optional
  Use rttov_const, Only :   &
        & rttov_magic_string  ,     rttov_magic_number  ,&
        & version_compatible_min  , version_compatible_max  ,&
        & sensor_id_hi        , sensor_id_mw        , sensor_id_ir   ,sensor_id_po   ,&
        & errorstatus_success , errorstatus_fatal   ,&
        & gas_id_mixed        , gas_id_watervapour  ,&
        & gas_id_ozone        , gas_id_wvcont       ,&
        & gas_id_co2          , gas_id_n2o          ,&
        & gas_id_co           , gas_id_ch4          ,&
        & sensor_name         , ngases_max          ,&
        & gas_name            , &
        & gas_unit_specconc  ,&
        & naer_max            ,&
        & nwcl_max            ,&
        & aer_name            ,&
        & wcl_name            , &
        & aer_id_inso         ,&
        & aer_id_waso         ,&
        & aer_id_soot         ,&
        & aer_id_ssam         ,&
        & aer_id_sscm         ,&
        & aer_id_minm         ,&
        & aer_id_miam         ,&
        & aer_id_micm         ,&
        & aer_id_mitr         ,&
        & aer_id_suso         ,&
        & aer_id_vola         ,&
        & wcl_id_stco         ,&
        & wcl_id_stma         ,&
        & wcl_id_cucc         ,&
        & wcl_id_cucp         ,&
        & wcl_id_cuma         ,&
        & deg2rad
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only :  &
        & rttov_coef      ,&
        & rttov_optpar_ir ,&
        & rttov_coef_scatt_ir 
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Integer(Kind=jpim), Intent (in)           :: file_lu     ! file logical unit number
  Integer(Kind=jpim), Optional, Intent (in) :: channels(:) ! list of channels to extract
  Logical,Optional,             Intent (in) :: aerosl
  Logical,Optional,             Intent (in) :: clouds
  Type( rttov_coef ),        Intent (inout) :: coef    ! coefficients
  Type(rttov_optpar_ir),     Intent (inout) :: optp
  Type(rttov_coef_scatt_ir), Intent (inout) :: coef_scatt_ir
  Integer(Kind=jpim), Intent (out) :: errorstatus          ! return code
End Subroutine
End Interface
