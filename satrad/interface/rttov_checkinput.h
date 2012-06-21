Interface
Subroutine rttov_checkinput( &
      & prof,        &! inout
      & coef,        &! in
      & errorstatus ) ! out 
  Use rttov_const, Only :   &
        & errorstatus_success ,&
        & errorstatus_warning ,&
        & errorstatus_fatal   ,&
        & nsurftype           ,&
        & nwatertype          ,&
        & gas_id_watervapour  ,&
        & gas_id_ozone        ,&
        & gas_id_co2          ,&
        & gas_id_co           ,&
        & gas_id_ch4          ,&
        & gas_id_n2o          ,&
        & tmax                ,&
        & tmin                ,&
        & qmax                ,&
        & qmin                ,&
        & o3max               ,&
        & o3min               ,&
        & co2max              ,&
        & co2min              ,&
        & comax              ,&
        & comin              ,&
        & n2omax              ,&
        & n2omin              ,&
        & ch4max              ,&
        & ch4min              ,&
        & clwmax              ,&
        & clwmin              ,&
        & pmax                ,&
        & pmin                ,&
        & wmax                ,&
        & zenmax              ,&
        & ctpmax              ,&
        & ctpmin              ,&
        & apply_reg_limits
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, Only : &
        & rttov_coef     ,&
        & profile_Type 
  Use rttov_global, Only: &
        & verbose_checkinput_warnings
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Type(profile_Type), Intent (inout) :: prof    ! input profiles
  Type( rttov_coef ), Intent (in) :: coef    ! coefficients
  Integer(Kind=jpim), Intent (out) :: errorstatus       ! return code
End Subroutine
End Interface
