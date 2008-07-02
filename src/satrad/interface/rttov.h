Interface
SUBROUTINE RTTOV &
     & (knpf, klenpf, ppres, pangl, azngl, pangs, azngs, lat, alt, ksurf, ksat, &
      & knchpf, kchan, kchin,kchpn, kprof, pav, psav, pssv, pcv, pemis, ifail, prad,  &
      & ptb, radov, rado, tau, tausfc,lsun, laerosl,lclouds, lsolar, lrefrac) 
  Use rttov_const, only :   &
       & errorstatus_warning ,&
       & errorstatus_fatal   ,&
       & sensor_id_mw        ,&
       & npolar_return,       &
       & npolar_compute 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_types, only : &
    & rttov_coef     ,&
    & rttov_coef_scatt_ir,&
    & rttov_optpar_ir,&
    & profile_type   ,&
    & transmission_type  ,&
    & radiance_type 
  USE MOD_CPARAM, ONLY : &
  & njpnsat  ,   &! Total max sats to be used
  & njplev   ,   &! No. of pressure levels
  & njpnav   ,   &! No. of profile variables
  & njpnsav  ,   &! No. of surface air variables
  & njpnssv  ,   &! No. of skin variables
  & njpncv   ,   &! No. of cloud variables
  & q_mixratio_to_ppmv  ,&
  & o3_mixratio_to_ppmv ,&
  & co2_mixratio_to_ppmv ,&
  & co_mixratio_to_ppmv  ,&
  & n2o_mixratio_to_ppmv ,&
  & ch4_mixratio_to_ppmv ,&
  & coef 
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  IMPLICIT NONE
  Integer(Kind=jpim) , INTENT(in) :: knpf           ! Number of profiles
  Integer(Kind=jpim) , INTENT(in) :: klenpf         ! Length of input  profile vectors
  Integer(Kind=jpim) , INTENT(in) :: ksat           ! Satellite index (see rttvi)
  Integer(Kind=jpim) , INTENT(in) :: knchpf         ! Number of output frequencies
  LOGICAL, INTENT(in) :: lsun
  LOGICAL, INTENT(in) :: laerosl         ! switch for cloud computations 
  LOGICAL, INTENT(in) :: lclouds         ! switch for cloud computations
  Integer(Kind=jpim) , INTENT(in) :: kchpn(knpf)      ! Channels used for each profile
  Integer(Kind=jpim) , INTENT(in) :: kchan(knchpf)    ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: kchin(knchpf)    ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: kprof(knchpf)    ! Profiles indices
  Integer(Kind=jpim) , INTENT(in) :: ksurf(knpf)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: ppres(njplev)    ! Pressure levels (hpa) of
  Logical, intent(in)             :: lsolar(knpf)    ! switch for solar computations
  Logical, intent(in)             :: lrefrac(knpf)   ! switch for refraction computations
  Real(Kind=jprb) , INTENT(in)    :: pangl(knpf)    ! Satellite local  zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: azngl(knpf)    ! Satellite local azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pangs(knpf)    ! Solar zenith angle at surface (deg)
  Real(Kind=jprb) , INTENT(in)    :: azngs(knpf)    ! Solar azimuth angle  (deg)
  Real(Kind=jprb) , INTENT(in)    :: lat(knpf)      ! Latitude of sounding
  Real(Kind=jprb) , INTENT(in)    :: alt(knpf)      ! Elevation of terrain 
  Real(Kind=jprb) , INTENT(in)    :: pav(njplev,njpnav,knpf)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: psav(njpnsav,knpf)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: pssv(njpnssv,knpf)    ! Surface skin variables
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,knpf)      ! Cloud variables
  Real(Kind=jprb) , INTENT(inout) :: pemis(knchpf)         !  surface emissivities
  Integer(Kind=jpim) , INTENT(out) :: ifail(knpf,njpnsat)  !  return flag
  Real(Kind=jprb) , INTENT(out)    :: prad(knchpf)         ! radiances (mw/cm-1/ster/sq.m)
  Real(Kind=jprb) , INTENT(out)    :: ptb(knchpf)          ! brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)    :: rado(knchpf)         ! overcast radiance at given
  Real(Kind=jprb) , INTENT(out)    :: radov(knchpf,2*njplev+2)
  Real(Kind=jprb) , INTENT(out)    :: tau(knchpf,njplev)  ! transmittance from each
  Real(Kind=jprb) , INTENT(out)    :: tausfc(knchpf)      ! transmittance from surface
End Subroutine
End Interface
