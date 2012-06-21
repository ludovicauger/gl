Interface
Subroutine rttov_checkinput_ad( &
      & prof,        &! in
      & prof_ad,     &! inout
      & coef) ! out 
  Use rttov_const, Only :   &
        & gas_id_watervapour  ,&
        & gas_id_ozone        ,&
        & gas_id_co2          ,&
        & gas_id_co           ,&
        & gas_id_n2o          ,&
        & gas_id_ch4          ,&
        & apply_reg_limits
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type 
  Use parkind1, Only : jpim     ,jprb
  Implicit None
  Type(profile_Type), Intent (in) :: prof    ! input profiles
  Type(profile_Type), Intent (inout) :: prof_ad    ! input profiles
  Type( rttov_coef ), Intent (in) :: coef    ! coefficients
End Subroutine
End Interface
