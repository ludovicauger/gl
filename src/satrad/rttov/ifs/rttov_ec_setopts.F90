!+ Set options structure from IFS input
!
SUBROUTINE RTTOV_EC_SETOPTS( &
     & coef, lcloud, linterp, ltracer, opts)

! Routine to set the RTTOV options structure given
! flags from the IFS.
!
! Niels Bormann, March 2011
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

Implicit None

  Type( rttov_coefs ), Intent(IN)     :: coef   ! RTTOV coefficient structure
  LOGICAL, INTENT(in) :: lcloud                 ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp                ! switch for internal RTTOV interpolation
  LOGICAL, DIMENSION(:), INTENT(in)   :: ltracer! switch for tracers
  Type( rttov_options), INTENT(inout) :: opts   ! RTTOV options structure
!INTF_END
 
  Character (len=16) :: NameOfRoutine = 'rttov_ec_setopts'

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_SETOPTS',0,ZHOOK_HANDLE)

  If(coef % coef % id_sensor == sensor_id_mw)Then
    opts % clw_data = lcloud
  Else
    opts % addclouds = lcloud
  EndIf
  opts % ozone_data = .true.
  If((coef % coef % nco2 > 0).and. (.not.linterp)) Then
    opts % co2_data = .true. 
  Endif
  If(coef % coef % nn2o > 0 .and. ltracer(2)) Then
    opts % n2o_data = .true. 
  Endif
  If(coef % coef % nch4 > 0 .and. ltracer(3)) Then
    opts % ch4_data = .true. 
  Endif
  If(coef % coef % nco > 0 .and. ltracer(4)) Then
    opts % co_data = .true. 
  Endif
  opts % addinterp = linterp

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_SETOPTS',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_SETOPTS
