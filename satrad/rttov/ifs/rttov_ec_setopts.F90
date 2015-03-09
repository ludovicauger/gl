!+ Set options structure from IFS input
!
SUBROUTINE RTTOV_EC_SETOPTS( &
     & coef, ec_opts, opts)

! Routine to set the RTTOV options structure given
! flags from the IFS.
!
! Niels Bormann, March 2011
! 01/02/2013 RTTOV-11 Update options structure 
! 27/06/2013 Cloudy IR: new options (A. Geer)
! 05/06/2914 Cloudy IR: added cldstr_threshold value (S. Migliorini)
!------------------------------------------------------

!INTF_OFF
  Use parkind1, Only : jprb

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_const, only :   &
     & sensor_id_mw
!INTF_ON

  Use rttov_types, only : &
    & rttov_coefs     ,&
    & rttov_options

  use rttov_ec_mod, only: rttov_ec_opts

Implicit None

  Type( rttov_coefs ), Intent(IN)     :: coef   ! RTTOV coefficient structure
  Type(rttov_ec_opts), INTENT(in)     :: ec_opts ! Options
  Type( rttov_options), INTENT(inout) :: opts   ! RTTOV options structure
!INTF_END
 
  Character (len=16) :: NameOfRoutine = 'rttov_ec_setopts'

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_SETOPTS',0,ZHOOK_HANDLE)

  If(coef % coef % id_sensor == sensor_id_mw)Then
    opts % rt_mw % clw_data = ec_opts%lcloud
  Else
    opts % rt_ir % addclouds = ec_opts%lcloud
    opts % rt_ir % cldstr_simple = ec_opts%lcldstr_simple
    opts % rt_ir % cldstr_threshold = ec_opts%cldstr_threshold
  EndIf
  opts % rt_ir % ozone_data = .true.
  If((coef % coef % nco2 > 0).and. ec_opts%ltracer(1)) Then
    opts % rt_ir % co2_data = .true. 
  Endif
  If(coef % coef % nn2o > 0 .and. ec_opts%ltracer(2)) Then
    opts % rt_ir % n2o_data = .true. 
  Endif
  If(coef % coef % nch4 > 0 .and. ec_opts%ltracer(3)) Then
    opts % rt_ir % ch4_data = .true. 
  Endif
  If(coef % coef % nco > 0 .and. ec_opts%ltracer(4)) Then
    opts % rt_ir % co_data = .true. 
  Endif
  opts % interpolation % addinterp = ec_opts%linterp

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_SETOPTS',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_SETOPTS
