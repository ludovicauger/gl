!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC_AD( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels, ntoplevels, nav, &
     & channels, lprofiles,                                          &
     & ppres,   pav,   pt2m, pq2m, ppsurf, pu10m, pv10m,                  &
     & pctp, pcfrac, ptskin, ksurf, emissivity_in,                           &
     & ppres_ad, pav_ad, pt2m_ad, pq2m_ad, ppsurf_ad, pu10m_ad, pv10m_ad, &
     & pctp_ad, pcfrac_ad, ptskin_ad, emissivity_in_ad,                      &
     & pzenith, pazimuth, psolzenith, psolazimuth,                   &
     & plat, plon, porog,                                            &
     & ec_opts,                                     &
     & ptb, ptb_ad, pcape)
!
!    This software was developed within the context of 
!    the EUMETSAT Satellite Application Facility on 
!    Numerical Weather Prediction (NWP SAF), under the 
!    Cooperation Agreement dated 25 November 1998, between 
!    EUMETSAT and the Met Office, UK, by one or more partners 
!    within the NWP SAF. The partners in the NWP SAF are 
!    the Met Office, ECMWF, KNMI and MeteoFrance.
! 
!    Copyright 2002, EUMETSAT, All Rights Reserved.
!
! Description:
! to compute multi-channel level to space transmittances,
! top of atmosphere radiances and brightness
! temperatures for many profiles and Ir/Mw sensors. 
! Compatible with RTTOV8 library but only able to
! run with coefficients created on RTTOV7 43 pressure levels
!
! Method
! see Matricardi et al QJ 2002 
! see Saunders et al QJ 1999 
! see: ECMWF Technical Memoranda 176/282/345 (Available from ECMWF)
!
! Current Code Owner: SAF NWP
!
! History:
! Version   Date        Comment
! -------   ----        -------
!          13/8/92.  For version 2.
!                    ksat added to argument list; ssu included;
!                    internal changes to move big arrays from commons to
!                    arguments and to introduce taskcommons
!           8/7/97   added ozone and extended water vapour in control vector
!        01/05/2000     F90 code
!        21/08/2000  Interface to rtint changed to include pref (surface reflectivity).
!                    (Stephen English)
!        17/08/2001  Thread safe (D.Salmond)
!        18/11/2003  Interface to RTTOV8 rttov_ad (D.Salmond)
!  1.0   04/12/2003  Optimisation (J Hague and D Salmond ECMWF)
!        10/05/2004  Update interface to RTTOV8 rttov_ad (D.Salmond)
!        17/05/2006  Fix bug in polarisation indexing (N Bormann)
!        09/08/2007  Revamp for RTTOV-9, 
!                    rename rttov_ec_ad from rttovad (N. Bormann)
!        10/02/2009  Flexible interface for tracers (R. Engelen)
!        08/03/2011  RTTOV-10 (N. Bormann)
!        20/07/2011  Update IFS/RTTOV interface (N. Bormann)
!        25/10/2011  Eff. diameter from Wyser (2003) instead of McFarqhar et al. (2003) (P. Lopez)
!                    Added option for CAPE-dependent cloud type definition.
!        20/11/2011  Bugfix (W. Bell)
!        03/08/2012  Cloudy IR AD was utterly wrong; also fixed layer/level indexing bugs (A. Geer) 
!        29/01/2013  RTTOV-11 (C. Lupu)
!        07/11/2012  Nullify profiles (P.Marguinaud)
!        27/06/2013  Interface improvements: options and PAV array (A. Geer)
!        14/10/2015  IR emissivity atlas (M.Matricardi)
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
! Declarations:
! Modules used:
!
  Use rttov_const, only :   &
     & errorstatus_fatal   ,&
     & errorstatus_success ,&
     & q_mixratio_to_ppmv  ,&
     & o3_mixratio_to_ppmv ,&
     & co2_mixratio_to_ppmv,&
     & n2o_mixratio_to_ppmv,&
     & ch4_mixratio_to_ppmv,&
     & co_mixratio_to_ppmv, &
     & gas_id_mixed,        &
     & gas_id_watervapour,  &
     & gas_id_ozone,        &
     & gas_id_n2o, &
     & gas_id_co2, &
     & gas_id_co, &
     & gas_id_ch4, &
     & sensor_id_ir,        &
     & inst_id_iasi,        &
     & sensor_id_hi,        &
     & watertype_ocean_water,&
     & ncldtyp,             &
     & rgp,                 &
     & rm,                  &
     & o3min,               &
     & co2min,              &
     & comin,               &
     & n2omin,              &
     & ch4min,              &
     & clwmin

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
#ifdef NECSX
use rttov_options_default_mod
#endif

  Use rttov_types, only : &
    & rttov_coefs     ,&
    & rttov_coef_scatt_ir,&
    & rttov_optpar_ir, &
    & profile_type   ,&
    & transmission_type  ,&
    & radiance_type ,      &
    & radiance2_type ,      &
    & rttov_chanprof,     &
    & rttov_options,      &
    & rttov_emissivity 

  USE MOD_CPARAM, ONLY : &
  & coef     ,   &! Combined coefficients
  & default_ocean_salinity     

  Use rttov_ec_traj, only : &
    & traj, traj_ad

  use rttov_ec_settings, only: &
    & ice_diameter_scheme, ice_optical_properties_scheme, &
    & min_liquid_cloud, min_ice_cloud, min_cape_convection, min_cfrac

  use rttov_ec_mod, only: rttov_ec_opts, ipav

  !
  Use parkind1, Only : jpim     ,jprb
  Use oml_mod,  Only : oml_my_thread
  USE YOMANCS  , ONLY : RMDI

  IMPLICIT NONE

#include "rttov_get_emis.intfb.h"
#include "rttov_ad.intfb.h"
#include "rttov_nullify_prof.intfb.h"
#include "rttov_ec_setopts.intfb.h"
#include "rttov_errorreport.intfb.h"


  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim), INTENT(in)  :: nchannels   ! Number of radiances
  Integer(Kind=jpim) , INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim) , INTENT(in) :: nlevels     ! Number of input levels
  Integer(Kind=jpim) , INTENT(in) :: ntoplevels  ! Number of top RTTOV levels
                                                 ! required for extension
  Integer(Kind=jpim) , INTENT(in) :: nav         ! Number atmospheric profile variables

  ! Array  arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: lprofiles(nchannels)! Profile indices
  Real(Kind=jprb)    , INTENT(in) :: ppres(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav(nlevels,nav,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: pt2m(nprofiles)! 2m-temperature
  Real(Kind=jprb) , INTENT(in)    :: pq2m(nprofiles)! 2m-humidity
  Real(Kind=jprb) , INTENT(in)    :: ppsurf(nprofiles)! Surface pressure [hPa]
  Real(Kind=jprb) , INTENT(in)    :: pu10m(nprofiles)! 10m-wind (u-component)
  Real(Kind=jprb) , INTENT(in)    :: pv10m(nprofiles)! 10m-wind (v-component)
  Real(Kind=jprb) , INTENT(in)    :: pctp (nprofiles) ! Cloud top pressure [hPa]
  Real(Kind=jprb) , INTENT(in)    :: pcfrac(nprofiles)! Cloud fraction
  Real(Kind=jprb) , INTENT(in)    :: ptskin(nprofiles)  ! Surface skin temperature
  Real(Kind=jprb) , INTENT(inout) :: ppres_ad(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors
  Real(Kind=jprb) , INTENT(inout) :: pav_ad(nlevels,nav,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(inout) :: pt2m_ad(nprofiles)! 2m-temperature
  Real(Kind=jprb) , INTENT(inout) :: pq2m_ad(nprofiles)! 2m-humidity
  Real(Kind=jprb) , INTENT(inout) :: ppsurf_ad(nprofiles)! Surface pressure [hPa]
  Real(Kind=jprb) , INTENT(inout) :: pu10m_ad(nprofiles)! 10m-wind (u-component)
  Real(Kind=jprb) , INTENT(inout) :: pv10m_ad(nprofiles)! 10m-wind (v-component)
  Real(Kind=jprb) , INTENT(inout) :: pctp_ad(nprofiles) ! Cloud top pressure [hPa]
  Real(Kind=jprb) , INTENT(inout) :: pcfrac_ad(nprofiles)! Cloud fraction
  Real(Kind=jprb) , INTENT(inout) :: ptskin_ad(nprofiles)  ! Surface skin temperature
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: plon(nprofiles)   ! Longitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]

  Type(rttov_ec_opts), INTENT(in) :: ec_opts ! Options

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity_in(nchannels)!  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: emissivity_in_ad(nchannels)!  surface emissivities


  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 

  Real(Kind=jprb) , INTENT(inout) :: ptb(nchannels)! brightness temperatures (K)
  Real(Kind=jprb) , INTENT(in)    :: ptb_ad(nchannels)! brightness temperatures (K)

  Real(Kind=jprb) , OPTIONAL, INTENT(in) :: pcape(nprofiles)  ! CAPE [J/kg]

! Local variables:

  Type( rttov_coefs ), pointer  :: coef_pt          ! combined coefficients 

  Type(profile_type)          :: profiles(nprofiles)
  Type(radiance_type)         :: radiancedata
  Type(transmission_type)     :: transmission
  Type(profile_type)          :: profiles_ad(nprofiles)
  Type(radiance_type)         :: radiancedata_ad
  Type(transmission_type)     :: transmission_ad
  Type(rttov_chanprof)        :: chanprof(nchannels)
  Type(rttov_options)         :: opts 
  Type(rttov_emissivity)      :: emissivity(nchannels), emissivity_ad(nchannels) 
  Type(radiance2_type)         :: radiancedata2
  Type(radiance2_type)         :: radiancedata2_ad


  Integer(Kind=jpim) :: j

  Character (len=80) :: errMessage  
  Character (len=11)  :: NameOfRoutine = 'rttov_ec_ad'

  Logical :: calcemis  (nchannels)

!  Real(Kind=jprb) :: emissivity_out(nchannels)!  output surface emissivities
!  Real(Kind=jprb) :: emissivity_out_ad(nchannels)!  

  Real(Kind=jprb), target :: p__p   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__t   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__q   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__o3  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__co2 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__clw (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__co  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__ch4 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__n2o (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__p   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__t   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__q   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__o3  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__co2 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__clw (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__co  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__ch4 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__n2o (nlevels+ntoplevels,nprofiles)

  Real(Kind=jprb), target :: p__cloud (ncldtyp, nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p__cfrac (nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p__icede (nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p_ad__cloud (ncldtyp, nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p_ad__cfrac (nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p_ad__icede (nlevels+ntoplevels-1, nprofiles)

  Real(Kind=jprb), target :: t__tau_total        (nchannels)
  Real(Kind=jprb), target :: t__tau_levels       (nlevels+ntoplevels, nchannels)
  Real(Kind=jprb), target :: t_ad__tau_total     (nchannels)
  Real(Kind=jprb), target :: t_ad__tau_levels    (nlevels+ntoplevels, nchannels)

  Real(Kind=jprb), target :: r__overcast         (nlevels+ntoplevels, nchannels)
  Real(Kind=jprb), target :: r__clear            (nchannels)
  Real(Kind=jprb), target :: r__cloudy           (nchannels)
  Real(Kind=jprb), target :: r__total            (nchannels)
  Real(Kind=jprb), target :: r__bt               (nchannels)
  Real(Kind=jprb), target :: r__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r__upclear          (nchannels)
  Real(Kind=jprb), target :: r__dnclear          (nchannels)
  Real(Kind=jprb), target :: r__refl_clear       (nchannels)
  Real(Kind=jprb), target :: r__refl             (nchannels)
  Real(Kind=jprb), target :: r__refldnclear      (nchannels)
  Real(Kind=jprb), target :: r__up               (nlevels+ntoplevels-1, nchannels)
  Real(Kind=jprb), target :: r__down             (nlevels+ntoplevels-1, nchannels)
  Real(Kind=jprb), target :: r__surf             (nlevels+ntoplevels-1, nchannels)
  Real(Kind=jprb), target :: r_ad__overcast         (nlevels+ntoplevels, nchannels)
  Real(Kind=jprb), target :: r_ad__clear            (nchannels)
  Real(Kind=jprb), target :: r_ad__cloudy           (nchannels)
  Real(Kind=jprb), target :: r_ad__total            (nchannels)
  Real(Kind=jprb), target :: r_ad__bt               (nchannels)
  Real(Kind=jprb), target :: r_ad__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r_ad__upclear          (nchannels)
  Real(Kind=jprb), target :: r_ad__dnclear          (nchannels)
  Real(Kind=jprb), target :: r_ad__refl_clear       (nchannels)
  Real(Kind=jprb), target :: r_ad__refl             (nchannels)
  Real(Kind=jprb), target :: r_ad__refldnclear      (nchannels)

  Real(Kind=jprb)        :: emissivity_atlas(nchannels)
  Real(Kind=jprb)        :: pcldl(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldl2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pcldl_ad(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldl2_ad(nlevels-1,nprofiles)

  Real(Kind=jprb)        :: pcldi(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldi2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pcldi_ad(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldi2_ad(nlevels-1,nprofiles)

  Real(Kind=jprb)        :: pclfraca(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pclfraca_ad(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pclfrac2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pclfrac2_ad(nlevels-1,nprofiles)

  Real(Kind=jprb), parameter :: pmr2dens = 100000._JPRB*rm/rgp

  Integer(Kind=jpim) :: n
  Integer(Kind=jpim) :: id
  Integer(Kind=jpim) :: itid

  Integer(Kind=jpim) :: ilev_top, ilev_bot, ilay_top, ilay_bot
  Integer(Kind=jpim) :: icld_type(nprofiles)
  Logical            :: ll_convective, ll_maritime

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_AD',0,ZHOOK_HANDLE)

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

  Call Rttov_Nullify_Prof (nprofiles, profiles)
  Call Rttov_Nullify_Prof (nprofiles, profiles_ad)

  errorstatus  = 0
  Nullify(coef_pt)
  coef_pt          => coef(ksat)

  ! Level index ranges
  ilev_top = ntoplevels+1
  ilev_bot = ntoplevels+nlevels

  ! Layer index ranges
  ilay_top = ntoplevels+1
  ilay_bot = ntoplevels+nlevels-1

  ppres_ad(:,:)    = 0.0_JPRB
  pav_ad(:,:,:)    = 0.0_JPRB
  pt2m_ad(:)       = 0.0_JPRB
  pq2m_ad(:)       = 0.0_JPRB
  ppsurf_ad(:)     = 0.0_JPRB
  pu10m_ad(:)      = 0.0_JPRB
  pv10m_ad(:)      = 0.0_JPRB
  ptskin_ad(:)     = 0.0_JPRB
  pctp_ad(:)       = 0.0_JPRB
  pcfrac_ad(:)     = 0.0_JPRB
  emissivity_in_ad(:) = 0.0_JPRB

  !  The terms "constant" and "variable" are employed here in the sense used 
  !  in variational analysis, i.e. an input variable is a parameter with
  !  respect to which a gradient will be calculated in the associated
  !  tangent linear (TL) and adjoint (AD) routines. 
  !

  If ( .Not. ec_opts%linterp .And. coef_pt % coef % nlevels /= nlevels ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of input levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%coef%id_platform,coef_pt%coef%id_sat,coef_pt%coef%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_AD',1,ZHOOK_HANDLE)

    Return
  End If

  Call rttov_ec_setopts(coef_pt, ec_opts, opts)
  opts % rt_all % switchrad = .true.  ! for adjoint only

  ! Associate profiles for general upper air data
  !------------------------------------------------

  Do j = 1, nprofiles
     profiles(j) % p   => p__p  (:,j)
     profiles(j) % t   => p__t  (:,j)
     profiles(j) % q   => p__q  (:,j)
     profiles(j) % o3  => p__o3 (:,j)
     profiles(j) % clw => p__clw(:,j)
     profiles_ad(j) % p   => p_ad__p  (:,j)
     profiles_ad(j) % t   => p_ad__t  (:,j)
     profiles_ad(j) % q   => p_ad__q  (:,j)
     profiles_ad(j) % o3  => p_ad__o3 (:,j)
     profiles_ad(j) % clw => p_ad__clw(:,j)
  End Do

  ! Associate profiles for clouds and trace gases if
  ! required 
  !-------------------------------------------------

  If ( opts % rt_ir % addclouds ) Then
    Do j = 1, nprofiles
      profiles(j) % cloud    => p__cloud(:,:,j)
      profiles(j) % cfrac    => p__cfrac(:,j)
      profiles(j) % icede    => p__icede(:,j)
      profiles(j) % idg = ice_diameter_scheme
      profiles(j) % ish = ice_optical_properties_scheme   

      profiles_ad(j) % cloud    => p_ad__cloud(:,:,j)
      profiles_ad(j) % cfrac    => p_ad__cfrac(:,j)
      profiles_ad(j) % icede    => p_ad__icede(:,j)
      profiles_ad(j) % idg = ice_diameter_scheme
      profiles_ad(j) % ish = ice_optical_properties_scheme   
    End Do
  End If

  If( opts % rt_ir % co2_data ) Then
    Do j = 1, nprofiles
       profiles(j) % co2 => p__co2(:,j)
       profiles_ad(j) % co2 => p_ad__co2(:,j)
    End Do
  Endif
  If( opts % rt_ir % n2o_data ) Then
    Do j = 1, nprofiles
       profiles(j) % n2o => p__n2o(:,j)
       profiles_ad(j) % n2o => p_ad__n2o(:,j)
    End Do
  Endif
  If( opts % rt_ir % ch4_data ) Then
    Do j = 1, nprofiles
       profiles(j) % ch4 => p__ch4(:,j)
       profiles_ad(j) % ch4 => p_ad__ch4(:,j)
    End Do
  Endif
  If( opts % rt_ir % co_data ) Then
    Do j = 1, nprofiles
       profiles(j) % co => p__co(:,j)
       profiles_ad(j) % co => p_ad__co(:,j)
    End Do
  Endif

  ! Fill profile information: IFS part
  !-----------------------------------------------------

  Do j = 1, nprofiles

     profiles(j) % date = (/-1,1,1/)   ! Not currently used by RTTOV
     profiles(j) % time = (/0,0,0/)      ! Not currently used by RTTOV

     profiles(j) % nlevels = nlevels+ntoplevels 
     profiles(j) % nlayers = profiles(j) % nlevels-1

     profiles(j) % p(ilev_top:ilev_bot) = ppres(:,j)
     profiles(j) % t(ilev_top:ilev_bot) = pav(:,ipav%t,j)
     profiles(j) % q(ilev_top:ilev_bot) = pav(:,ipav%q,j) * q_mixratio_to_ppmv
     profiles(j) % o3(ilev_top:ilev_bot) = pav(:,ipav%o3,j) * o3_mixratio_to_ppmv
     Where(profiles(j) % o3(ilev_top:ilev_bot) < 2._JPRB*o3min) &
      &     profiles(j) % o3(ilev_top:ilev_bot) = 2._JPRB*o3min

     Where( pav(:,ipav%l,j) > clwmin)
       profiles(j) % clw(ilev_top:ilev_bot) = pav(:,ipav%l,j)
     ElseWhere
       profiles(j) % clw(ilev_top:ilev_bot) = clwmin
     End Where

     ! Clouds (note these are layer quantities, so take average of two levels)

     If ( opts % rt_ir % addclouds ) Then
       profiles(j) % cloud = 0.0_JPRB
       profiles(j) % cfrac = 0.0_JPRB
       profiles(j) % icede = 0.0_JPRB

       ! Liquid clouds
       pcldl(:,j) = pmr2dens * pav(:,ipav%l,j) * ppres(:,j) / pav(:,ipav%t,j)
       pcldl2(:,j) = (pcldl(1:nlevels-1,j)+pcldl(2:nlevels,j))/2._JPRB

       ll_convective = .false.
       If (present(pcape)) ll_convective = (pcape(j) > min_cape_convection) ! CAPE larger than 250 J.kg^-1        
       ll_maritime = (ksurf(j) == 1)
       If (      ll_convective .and.      ll_maritime ) icld_type(j) = 5 ! Maritime    cumulus 
       If (      ll_convective .and.(.not.ll_maritime)) icld_type(j) = 3 ! Continental cumulus 
       If ((.not.ll_convective).and.      ll_maritime ) icld_type(j) = 2 ! Maritime    stratus 
       If ((.not.ll_convective).and.(.not.ll_maritime)) icld_type(j) = 1 ! Continental stratus 

       Where(pcldl2(:,j) > min_liquid_cloud) 
         profiles(j) % cloud(icld_type(j),ilay_top:ilay_bot) = pcldl2(:,j)
             End Where

       ! Cirrus/ice clouds
       pcldi(:,j) = pmr2dens * pav(:,ipav%i,j) * ppres(:,j) / pav(:,ipav%t,j)
       pcldi2(:,j) = (pcldi(1:nlevels-1,j)+pcldi(2:nlevels,j))/2._JPRB

       Where( pcldi2(:,j) >  min_ice_cloud )
         profiles(j) % cloud(6,ilay_top:ilay_bot) = pcldi2(:,j)
           End Where

       ! Cloud fraction
       pclfraca(:,j) = (pav(1:nlevels-1,ipav%a,j)+pav(2:nlevels,ipav%a,j))/2._JPRB
       pclfrac2(:,j) = pclfraca(:,j)
       where(pclfraca(:,j) > 1.0_JPRB) pclfrac2(:,j) = 1.0_JPRB
       where(pclfraca(:,j) < 0.0_JPRB) pclfrac2(:,j) = 0.0_JPRB

       Where((pcldl2(:,j) > min_liquid_cloud .or. pcldi2(:,j) >  min_ice_cloud) .and. pclfrac2(:,j) > min_cfrac)
         profiles(j) % cfrac(ilay_top:ilay_bot) = pclfrac2(:,j)
       End Where


     End If

     ! Other gases

     If(  opts % rt_ir % co2_data) Then
       profiles(j) % co2(ilev_top:ilev_bot) = pav(:,ipav%co2,j) * co2_mixratio_to_ppmv
       Where( profiles(j) % co2(ilev_top:ilev_bot) < 2._JPRB*co2min) &
        &     profiles(j) % co2(ilev_top:ilev_bot) = 2._JPRB*co2min
     Endif

     If( opts % rt_ir % n2o_data) Then
       profiles(j) % n2o(ilev_top:ilev_bot) = pav(:,ipav%n2o,j) * n2o_mixratio_to_ppmv
       Where( profiles(j) % n2o(ilev_top:ilev_bot) < 2._JPRB*n2omin) &
        &     profiles(j) % n2o(ilev_top:ilev_bot) = 2._JPRB*n2omin
     Endif

     If( opts % rt_ir % ch4_data) Then
       profiles(j) % ch4(ilev_top:ilev_bot) = pav(:,ipav%ch4,j) * ch4_mixratio_to_ppmv
       Where( profiles(j) % ch4(ilev_top:ilev_bot) < 2._JPRB*ch4min) &
        &     profiles(j) % ch4(ilev_top:ilev_bot) = 2._JPRB*ch4min
     Endif

     If( opts % rt_ir % co_data) Then
       profiles(j) % co(ilev_top:ilev_bot) = pav(:,ipav%co,j) * co_mixratio_to_ppmv
       Where( profiles(j) % co(ilev_top:ilev_bot) < 2._JPRB*comin) &
        &     profiles(j) % co(ilev_top:ilev_bot) = 2._JPRB*comin
     Endif

     ! Fill surface data

     profiles(j) % s2m % t = pt2m(j)
     profiles(j) % s2m % q = pq2m(j) * q_mixratio_to_ppmv
     profiles(j) % s2m % p = ppsurf(j)
     profiles(j) % s2m % u = pu10m(j)
     profiles(j) % s2m % v = pv10m(j)
     profiles(j) % s2m % o = pav(nlevels,ipav%o3,j) * o3_mixratio_to_ppmv ! doesn't seem to be used 
     profiles(j) % s2m % wfetc = 100000.0_JPRB ! used for solar computations only

     profiles(j) % skin % t = ptskin(j)
     profiles(j) % skin % fastem(1)  = 0.0_JPRB
     profiles(j) % skin % fastem(2)  = 0.0_JPRB
     profiles(j) % skin % fastem(3)  = 0.0_JPRB
     profiles(j) % skin % fastem(4)  = 0.0_JPRB
     profiles(j) % skin % fastem(5)  = 0.0_JPRB
     profiles(j) % skin % surftype   = ksurf(j)
     profiles(j) % skin % watertype  = watertype_ocean_water ! Ignore freshwater for now
     profiles(j) % skin % salinity   = default_ocean_salinity

     ! Fill cloud and other data

     profiles(j) % ctp            = pctp(j)
     profiles(j) % cfraction      = pcfrac(j)

     profiles(j) % zenangle       = pzenith(j)
     profiles(j) % azangle        = pazimuth(j)
     profiles(j) % sunzenangle    = psolzenith(j)
     profiles(j) % sunazangle     = psolazimuth(j)

     profiles(j) % latitude       = plat(j)
     profiles(j) % longitude      = plon(j)
     profiles(j) % elevation      = porog(j)/1000.0_JPRB   ! km
     profiles(j) % snow_frac      = 0.0_JPRB          ! Not used
     profiles(j) % soil_moisture  = RMDI              ! Not used

     ! For Zeeman calculations only - needs to be done properly
     profiles(j) % be             = 0.5_JPRB   ! gauss
     profiles(j) % cosbk          = 0.0_JPRB

  End Do

  ! Fill profile information: Reference profile extension at top
  !-------------------------------------------------------------

  If ( ntoplevels > 0 ) Then
    Do j = 1, nprofiles
      profiles(j) % p(1:ntoplevels) = coef_pt % coef % ref_prfl_p(1:ntoplevels)

      id = coef_pt % coef % fmv_gas_pos(gas_id_mixed)
      profiles(j) % t(1:ntoplevels) = coef_pt % coef % ref_prfl_t(1:ntoplevels,id)

      id = coef_pt % coef % fmv_gas_pos(gas_id_watervapour)
      profiles(j) % q(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)

      id = coef_pt % coef % fmv_gas_pos(gas_id_ozone)
      profiles(j) % o3(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)

      ! Cloud already set to zero above by default

      If( opts % rt_ir % co2_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_co2)
        profiles(j) % co2(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)
      EndIf
      If( opts % rt_ir % n2o_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_n2o)
        profiles(j) % n2o(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)
      EndIf
      If( opts % rt_ir % ch4_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_ch4)
        profiles(j) % ch4(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)
      EndIf
      If( opts % rt_ir % co_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_co)
        profiles(j) % co(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)
      EndIf
    End Do
  EndIf

  ! AD...

  Do j = 1, nprofiles

     profiles_ad(j) % date = (/0,0,0/)      ! Not currently used by RTTOV
     profiles_ad(j) % time = (/0,0,0/)      ! Not currently used by RTTOV

     profiles_ad(j) % nlevels = nlevels + ntoplevels
     profiles_ad(j) % nlayers = profiles_ad(j) % nlevels-1

     profiles_ad(j) % p    (:) = 0.0_JPRB
     profiles_ad(j) % t    (:) = 0.0_JPRB
     profiles_ad(j) % q    (:) = 0.0_JPRB
     profiles_ad(j) % o3   (:) = 0.0_JPRB
     profiles_ad(j) % clw  (:) = 0.0_JPRB

     If ( opts % rt_ir % addclouds ) Then
       profiles_ad(j) % cloud = 0.0_JPRB
       profiles_ad(j) % cfrac = 0.0_JPRB
       profiles_ad(j) % icede = 0.0_JPRB
     Endif

     If( opts % rt_ir % co2_data) Then
       profiles_ad(j) % co2  (:) = 0.0_JPRB
     Endif

     If( opts % rt_ir % n2o_data) Then
       profiles_ad(j) % n2o  (:) = 0.0_JPRB
     Endif

     If( opts % rt_ir % ch4_data) Then
       profiles_ad(j) % ch4  (:) = 0.0_JPRB
     Endif

     If( opts % rt_ir % co_data) Then
       profiles_ad(j) % co  (:) = 0.0_JPRB
     Endif

     ! Fill surface data

     profiles_ad(j) % s2m % t = 0.0_JPRB
     profiles_ad(j) % s2m % q = 0.0_JPRB
     profiles_ad(j) % s2m % p = 0.0_JPRB
     profiles_ad(j) % s2m % u = 0.0_JPRB
     profiles_ad(j) % s2m % v = 0.0_JPRB
     profiles_ad(j) % s2m % o = 0.0_JPRB
     profiles_ad(j) % s2m % wfetc = 0.0_JPRB

     profiles_ad(j) % skin % t = 0.0_JPRB
     profiles_ad(j) % skin % fastem(1)  = 0.0_JPRB
     profiles_ad(j) % skin % fastem(2)  = 0.0_JPRB
     profiles_ad(j) % skin % fastem(3)  = 0.0_JPRB
     profiles_ad(j) % skin % fastem(4)  = 0.0_JPRB
     profiles_ad(j) % skin % fastem(5)  = 0.0_JPRB
     profiles_ad(j) % skin % surftype   = ksurf(j)
     profiles_ad(j) % skin % watertype  = watertype_ocean_water
     profiles_ad(j) % skin % salinity   = 0.0_JPRB      ! in %o

     ! Fill cloud and other data

     profiles_ad(j) % ctp            = 0.0_JPRB
     profiles_ad(j) % cfraction      = 0.0_JPRB

     profiles_ad(j) % zenangle       = 0.0_JPRB
     profiles_ad(j) % azangle        = 0.0_JPRB
     profiles_ad(j) % sunzenangle    = 0.0_JPRB
     profiles_ad(j) % sunazangle     = 0.0_JPRB

     profiles_ad(j) % latitude       = 0.0_JPRB
     profiles_ad(j) % longitude      = 0.0_JPRB
     profiles_ad(j) % elevation      = 0.0_JPRB   ! km
     profiles_ad(j) % snow_frac      = 0.0_JPRB               ! Not used
     profiles_ad(j) % soil_moisture  = 0.0_JPRB               ! Not used

     ! For Zeeman calculations only - needs to be done properly
     profiles_ad(j) % be             = 0.0_JPRB   ! gauss
     profiles_ad(j) % cosbk          = 0.0_JPRB

  End Do

  transmission % tau_total       => t__tau_total   ! These are used in direct
  transmission % tau_levels      => t__tau_levels  ! model only
  transmission_ad % tau_total    => t_ad__tau_total   
  transmission_ad % tau_levels   => t_ad__tau_levels  

  radiancedata % clear       => r__clear
  radiancedata % cloudy      => r__cloudy
  radiancedata % total       => r__total
  radiancedata % bt          => r__bt
  radiancedata % bt_clear    => r__bt_clear
  radiancedata2 % upclear    => r__upclear
  radiancedata2 % dnclear    => r__dnclear
  radiancedata2 % refldnclear    => r__refldnclear
  radiancedata % refl_clear  => r__refl_clear
  radiancedata % refl        => r__refl
  radiancedata % overcast    => r__overcast
  radiancedata2 % up          => r__up
  radiancedata2 % down        => r__down
  radiancedata2 % surf        => r__surf
  radiancedata_ad % clear    => r_ad__clear
  radiancedata_ad % cloudy   => r_ad__cloudy
  radiancedata_ad % total    => r_ad__total
  radiancedata_ad % bt       => r_ad__bt
  radiancedata_ad % bt_clear => r_ad__bt_clear
  radiancedata2_ad % upclear  => r_ad__upclear
  radiancedata2_ad % dnclear  => r_ad__dnclear
  radiancedata_ad % refl_clear=> r_ad__refl_clear
  radiancedata_ad % overcast => r_ad__overcast
  radiancedata_ad % refl     => r_ad__refl
  radiancedata2_ad % refldnclear    => r_ad__refldnclear
  ! Further preparations
  !-----------------------------------------
  
  Do j = 1,nchannels
    chanprof(j) % chan = channels(j)
    chanprof(j) % prof = lprofiles(j)
  End Do

    ! IR EMIS FROM UW ATLAS
  IF (coef_pt%coef%id_sensor == sensor_id_hi) THEN
    IF(coef_pt%coef%id_inst  == inst_id_iasi) THEN

      call rttov_get_emis(errorstatus,                   & ! out
                          & opts,                        & ! in
                          & chanprof,                    & ! in
                          & profiles,                    & ! in
                          & coef_pt%coef,                & ! in
                          & emissivity=emissivity_atlas)   ! out
      emissivity_in=emissivity_atlas
    endif
  endif

  Do j = 1,nchannels
     calcemis(j) = .false.
     If( emissivity_in(j)  > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity_in(j) < .01_JPRB ) calcemis(j) = .true.
!     chanprof(j) % chan = channels(j)
!     chanprof(j) % prof = lprofiles(j)
     emissivity(j) % emis_in = emissivity_in(j)
     emissivity(j) % emis_out = 0
  End Do

  radiancedata_ad % clear    = 0.0_JPRB
  radiancedata_ad % cloudy   = 0.0_JPRB
  radiancedata_ad % total    = 0.0_JPRB
  radiancedata_ad % bt       = ptb_ad     ! Others ignored 
  radiancedata_ad % bt_clear = 0.0_JPRB   ! by RTTOV
  radiancedata2_ad % upclear  = 0.0_JPRB
  radiancedata2_ad % dnclear  = 0.0_JPRB
  radiancedata_ad % refl_clear= 0.0_JPRB
  radiancedata_ad % refl = 0.0_JPRB
  radiancedata_ad % overcast = 0.0_JPRB
  radiancedata2_ad % refldnclear= 0.0_JPRB

  transmission_ad % tau_total  = 0.0_JPRB
  transmission_ad % tau_levels = 0.0_JPRB

  emissivity_ad(1:nchannels) % emis_in = 0.0_JPRB
  emissivity_ad(1:nchannels) % emis_out = 0.0_JPRB

  call rttov_ad( &
      & errorstatus,     &! out
      & chanprof,        &! in
      & opts,            &! in
      & profiles,        &! in 
      & profiles_ad,     &! inout 
      & coef_pt,         &! in
      & transmission,    &! inout
      & transmission_ad, &! inout
      & radiancedata,                 &! inout 
      & radiancedata_ad,              &! inout 
      & calcemis = calcemis,          &! in
      & emissivity = emissivity,      &! inout 
      & emissivity_ad = emissivity_ad) ! inout


  ptb = radiancedata % bt
  emissivity_in_ad = emissivity_ad % emis_in


  pclfrac2_ad =0.0_JPRB
  pclfraca_ad =0.0_JPRB
  pcldl2_ad   =0.0_JPRB
  pcldi2_ad   =0.0_JPRB
  pcldl_ad    =0.0_JPRB
  pcldi_ad    =0.0_JPRB

  Do j = 1, nprofiles

     ! AD: Fill upper air data

     If ( opts % rt_ir % addclouds ) Then

       ! Cloud fraction
       Where((pcldl2(:,j) > min_liquid_cloud .or. pcldi2(:,j) >  min_ice_cloud) .and. pclfrac2(:,j) > min_cfrac)
         pclfrac2_ad(:,j) = pclfrac2_ad(:,j) + profiles_ad(j) % cfrac(ilay_top:ilay_bot)
             End Where

       pclfraca_ad(:,j) = pclfrac2_ad(:,j)
       where(pclfraca(:,j) > 1.0_JPRB) pclfraca_ad(:,j) = 0.0_JPRB
       where(pclfraca(:,j) < 0.0_JPRB) pclfraca_ad(:,j) = 0.0_JPRB
  
       pav_ad(1:nlevels-1,ipav%a,j) = pav_ad(1:nlevels-1,ipav%a,j) + pclfraca_ad(:,j)/2._JPRB
       pav_ad(2:nlevels,ipav%a,j)   = pav_ad(2:nlevels,ipav%a,j)   + pclfraca_ad(:,j)/2._JPRB

       ! Cirrus
       Where(pcldi2(:,j) >  min_ice_cloud)
         pcldi2_ad(:,j)   = pcldi2_ad(:,j)   + profiles_ad(j) % cloud(6,ilay_top:ilay_bot)
       End Where

       pcldi_ad(1:nlevels-1,j) = pcldi_ad(1:nlevels-1,j) + pcldi2_ad(:,j)/2._JPRB
       pcldi_ad(2:nlevels,  j) = pcldi_ad(2:nlevels,  j) + pcldi2_ad(:,j)/2._JPRB
       pav_ad(:,ipav%i,j) = pav_ad(:,ipav%i,j) + pcldi_ad(:,j) * pmr2dens * ppres(:,j)/pav(:,ipav%t,j)
       ppres_ad(:,j) = ppres_ad(:,j) + pcldi_ad(:,j) * pmr2dens * pav(:,ipav%i,j)/pav(:,ipav%t,j)
       pav_ad(:,ipav%t,j) = pav_ad(:,ipav%t,j) - pcldi_ad(:,j) * pmr2dens * pav(:,ipav%i,j)*ppres(:,j)/pav(:,ipav%t,j)**2

       ! Liquid cloud
       Where(pcldl2(:,j) > min_liquid_cloud)
         pcldl2_ad(:,j)   = pcldl2_ad(:,j)   + profiles_ad(j) % cloud(icld_type(j),ilay_top:ilay_bot)
       End Where

       pcldl_ad(1:nlevels-1,j) = pcldl_ad(1:nlevels-1,j) + pcldl2_ad(:,j)/2._JPRB
       pcldl_ad(2:nlevels,  j) = pcldl_ad(2:nlevels,  j) + pcldl2_ad(:,j)/2._JPRB
       pav_ad(:,ipav%l,j) = pav_ad(:,ipav%l,j) + pcldl_ad(:,j) * pmr2dens * ppres(:,j)/pav(:,ipav%t,j)
       ppres_ad(:,j) = ppres_ad(:,j) + pcldl_ad(:,j) * pmr2dens * pav(:,ipav%l,j)/pav(:,ipav%t,j)
       pav_ad(:,ipav%t,j) = pav_ad(:,ipav%t,j) - pcldl_ad(:,j) * pmr2dens * pav(:,ipav%l,j)*ppres(:,j)/pav(:,ipav%t,j)**2

     End If

     ppres_ad(:,j) = ppres_ad(:,j) + profiles_ad(j) % p(ilev_top:ilev_bot)
     pav_ad(:,ipav%t,j) = pav_ad(:,ipav%t,j) + profiles_ad(j) % t(ilev_top:ilev_bot)
     pav_ad(:,ipav%q,j) = pav_ad(:,ipav%q,j) + profiles_ad(j) % q(ilev_top:ilev_bot)  * q_mixratio_to_ppmv
     Where( pav(:,ipav%o3,j) * o3_mixratio_to_ppmv >= 2._JPRB*o3min)
       pav_ad(:,ipav%o3,j) = pav_ad(:,ipav%o3,j) + profiles_ad(j) % o3(ilev_top:ilev_bot) * o3_mixratio_to_ppmv
     End Where
     Where( pav(:,ipav%l,j) > clwmin)
       pav_ad(:,ipav%l,j) = pav_ad(:,ipav%l,j) + profiles_ad(j) % clw(ilev_top:ilev_bot) 
     End Where

     ! Other gases

     If( opts % rt_ir % co2_data) Then
       Where( pav(:,ipav%co2,j) * co2_mixratio_to_ppmv > 2._JPRB*co2min )
         pav_ad(:,ipav%co2,j) = pav_ad(:,ipav%co2,j) &
          &  + profiles_ad(j) % co2(ilev_top:ilev_bot) * co2_mixratio_to_ppmv
       End Where
     Endif

     If( opts % rt_ir % n2o_data) Then
       Where( pav(:,ipav%n2o,j) * n2o_mixratio_to_ppmv > 2._JPRB*n2omin )
         pav_ad(:,ipav%n2o,j) = pav_ad(:,ipav%n2o,j) &
          &  + profiles_ad(j) % n2o(ilev_top:ilev_bot) * n2o_mixratio_to_ppmv
       End Where
     Endif

     If( opts % rt_ir % ch4_data) Then
       Where( pav(:,ipav%ch4,j) * ch4_mixratio_to_ppmv > 2._JPRB*ch4min )
         pav_ad(:,ipav%ch4,j) = pav_ad(:,ipav%ch4,j) &
          &  + profiles_ad(j) % ch4(ilev_top:ilev_bot) * ch4_mixratio_to_ppmv
       End Where
     Endif

     If( opts % rt_ir % co_data) Then
       Where( pav(:,ipav%co,j) * co_mixratio_to_ppmv > 2._JPRB*comin )
         pav_ad(:,ipav%co,j) = pav_ad(:,ipav%co,j) &
          &  + profiles_ad(j) % co(ilev_top:ilev_bot) * co_mixratio_to_ppmv
       End Where
     Endif

     ! Fill surface data

     pt2m_ad(j) = pt2m_ad(j) + profiles_ad(j) % s2m % t  
     pq2m_ad(j) = pq2m_ad(j) &
      &  + profiles_ad(j) % s2m % q * q_mixratio_to_ppmv
     ppsurf_ad(j) = ppsurf_ad(j) + profiles_ad(j) % s2m % p 
     pu10m_ad(j) = pu10m_ad(j) + profiles_ad(j) % s2m % u 
     pv10m_ad(j) = pv10m_ad(j) + profiles_ad(j) % s2m % v 
     pav_ad(nlevels,ipav%o3,j) = pav_ad(nlevels,ipav%o3,j) &
      &  + profiles_ad(j) % s2m % o * o3_mixratio_to_ppmv 

     ptskin_ad(j) = ptskin_ad(j) + profiles_ad(j) % skin % t  

     ! Fill cloud and other data

     pctp_ad(j) = pctp_ad(j) + profiles_ad(j) % ctp 
     pcfrac_ad(j) = pcfrac_ad(j) + profiles_ad(j) % cfraction 

  End Do

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_AD',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_AD
