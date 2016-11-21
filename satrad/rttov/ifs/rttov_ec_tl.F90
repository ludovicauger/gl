!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC_TL( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels, ntoplevels, nav, &
     & channels, lprofiles,                                          &
     & ppres, pav, pt2m, pq2m, ppsurf, pu10m, pv10m,                      &
     & pctp, pcfrac, ptskin, ksurf, emissivity_in,                           &
     & ppres_tl, pav_tl, pt2m_tl, pq2m_tl, ppsurf_tl, pu10m_tl, pv10m_tl, &
     & pctp_tl, pcfrac_tl, ptskin_tl, emissivity_in_tl,                      &
     & pzenith, pazimuth, psolzenith, psolazimuth,                   &
     & plat, plon, porog,                                            &
     & ec_opts,                                     &
     & ptbclr,ptbclr_tl,ptbtot,ptbtot_tl, pcape)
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
!        18/11/2003  Interface to RTTOV8 rttov_tl (D.Salmond)
!  1.0   04/12/2003  Optimisation (J Hague and D Salmond ECMWF)
!        10/05/2004  Update interface to RTTOV8 rttov_tl (D.Salmond)
!        17/05/2006  Fix bug in polarisation indexing (N Bormann)
!        09/08/2007  Revamp for RTTOV-9, 
!                    rename rttov_ec_tl from rttovtl (N. Bormann)
!        10/02/2009  Flexible interface for tracers (R. Engelen)
!        08/03/2011  RTTOV-10 (N. Bormann)
!        20/07/2011  Update IFS/RTTOV interface (N. Bormann)
!        25/10/2011  Eff. diameter from Wyser (2003) instead of McFarqhar et al. (2003) (P. Lopez)
!                    Added option for CAPE-dependent cloud type definition.
!        03/08/2012  Cloudy IR TL was wrong; also fixed layer/level indexing bugs (A. Geer) 
!        07/11/2012  Nullify profiles (P.Marguinaud)
!        29/01/2013  Update RTTOV-11 interface (c. Lupu)
!        27/06/2013  Interface improvements: options and PAV array (A. Geer)
!        17/06/2014  Added check on minimum cloud fraction (S. Migliorini)
!        14/10/2015  IR emissivity atlas (M. Matricardi)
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
     & gas_id_co2,          &
     & gas_id_n2o,          &
     & gas_id_ch4,          &
     & gas_id_co,           &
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
  USE YOMLUN, ONLY : NULERR

  Use rttov_types, only : &
    & rttov_coefs     ,&
    & rttov_coef_scatt_ir,&
    & rttov_optpar_ir, &
    & profile_type   ,&
    & transmission_type  ,&
    & radiance_type,      &
    & rttov_chanprof,     &
    & rttov_options,     &
    & rttov_emissivity
   

  USE MOD_CPARAM, ONLY : &
  & coef     ,   &! Combined coefficients
  & default_ocean_salinity


  Use rttov_ec_traj, only : &
    & traj, traj_tl 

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
#include "rttov_tl.intfb.h"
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
  Real(Kind=jprb) , INTENT(in)    :: ptskin(nprofiles) ! Surface skin temperature
  Real(Kind=jprb) , INTENT(in)    :: ppres_tl(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav_tl(nlevels,nav,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: pt2m_tl(nprofiles)! 2m-temperature
  Real(Kind=jprb) , INTENT(in)    :: pq2m_tl(nprofiles)! 2m-humidity
  Real(Kind=jprb) , INTENT(in)    :: ppsurf_tl(nprofiles)! Surface pressure [hPa]
  Real(Kind=jprb) , INTENT(in)    :: pu10m_tl(nprofiles)! 10m-wind (u-component)
  Real(Kind=jprb) , INTENT(in)    :: pv10m_tl(nprofiles)! 10m-wind (v-component)
  Real(Kind=jprb) , INTENT(in)    :: pctp_tl(nprofiles) ! Cloud top pressure [hPa]
  Real(Kind=jprb) , INTENT(in)    :: pcfrac_tl(nprofiles)! Cloud fraction
  Real(Kind=jprb) , INTENT(in)    :: ptskin_tl(nprofiles) ! Surface skin temperature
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
  Real(Kind=jprb) , INTENT(inout) :: emissivity_in_tl(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 

  Real(Kind=jprb) , INTENT(out)   :: ptbclr(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbclr_tl(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbtot(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbtot_tl(nchannels)! clear brightness temperatures (K)

  Real(Kind=jprb) , OPTIONAL, INTENT(in) :: pcape(nprofiles)  ! CAPE [J/kg]

! Local variables:

  Type( rttov_coefs ), pointer  :: coef_pt  ! combined coefficients 

  Type(profile_type)          :: profiles(nprofiles)
  Type(radiance_type)         :: radiancedata, radiancedata_tl
  Type(transmission_type)     :: transmission
  Type(profile_type)          :: profiles_tl(nprofiles)
  Type(transmission_type)     :: transmission_tl
  Type(rttov_chanprof)        :: chanprof(nchannels)
  Type(rttov_options)         :: opts 

  Integer(Kind=jpim) :: j,ilev

  Character (len=80) :: errMessage  
  Character (len=11)  :: NameOfRoutine = 'rttov_ec_tl'

  Logical :: calcemis  (nchannels)
  Type(rttov_emissivity)         :: emissivity(nchannels), emissivity_tl(nchannels) 

  Real(Kind=jprb), target :: p__p   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__t   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__q   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__o3  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__co2 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__clw (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__co  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__ch4 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__n2o (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__p   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__t   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__q   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__o3  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__co2 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__clw (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__co  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__ch4 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__n2o (nlevels+ntoplevels,nprofiles)

  Real(Kind=jprb), target :: p__cloud (ncldtyp, nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p__cfrac (nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p__icede (nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p_tl__cloud (ncldtyp, nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p_tl__cfrac (nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p_tl__icede (nlevels+ntoplevels-1, nprofiles)

  Real(Kind=jprb), target :: t__tau_total        (nchannels)
  Real(Kind=jprb), target :: t__tau_levels       (nlevels+ntoplevels, nchannels)
  Real(Kind=jprb), target :: t_tl__tau_total        (nchannels)
  Real(Kind=jprb), target :: t_tl__tau_levels       (nlevels+ntoplevels, nchannels)

  Real(Kind=jprb), target :: r__overcast         (nlevels, nchannels)
  Real(Kind=jprb), target :: r__clear            (nchannels)
  Real(Kind=jprb), target :: r__cloudy           (nchannels)
  Real(Kind=jprb), target :: r__total            (nchannels)
  Real(Kind=jprb), target :: r__bt               (nchannels)
  Real(Kind=jprb), target :: r__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r__upclear          (nchannels)
  Real(Kind=jprb), target :: r__dnclear          (nchannels)
  Real(Kind=jprb), target :: r__refl_clear       (nchannels)
  Real(Kind=jprb), target :: r__refl             (nchannels)
  Real(Kind=jprb), target :: r__up               (nlevels+ntoplevels-1, nchannels)
  Real(Kind=jprb), target :: r__down             (nlevels+ntoplevels-1, nchannels)
  Real(Kind=jprb), target :: r__surf             (nlevels+ntoplevels-1, nchannels)
  Real(Kind=jprb), target :: r_tl__overcast         (nlevels+ntoplevels, nchannels)
  Real(Kind=jprb), target :: r_tl__clear            (nchannels)
  Real(Kind=jprb), target :: r_tl__cloudy           (nchannels)
  Real(Kind=jprb), target :: r_tl__total            (nchannels)
  Real(Kind=jprb), target :: r_tl__bt               (nchannels)
  Real(Kind=jprb), target :: r_tl__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r_tl__upclear          (nchannels)
  Real(Kind=jprb), target :: r_tl__dnclear          (nchannels)
  Real(Kind=jprb), target :: r_tl__refl_clear       (nchannels)
  Real(Kind=jprb), target :: r_tl__refl             (nchannels)

  Real(Kind=jprb)        :: emissivity_atlas(nchannels)
  Real(Kind=jprb)        :: pcldl(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldl2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pcldl_tl(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldl2_tl(nlevels-1,nprofiles)

  Real(Kind=jprb)        :: pcldi(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldi2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pcldi_tl(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldi2_tl(nlevels-1,nprofiles)

  Real(Kind=jprb)        :: pclfraca(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pclfraca_tl(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pclfrac2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pclfrac2_tl(nlevels-1,nprofiles)

  Real(Kind=jprb), parameter :: pmr2dens = 100000._JPRB*rm/rgp

  Integer(Kind=jpim) :: n
  Integer(Kind=jpim) :: id
  Integer(Kind=jpim) :: itid

  Integer(Kind=jpim) :: ilev_top, ilev_bot, ilay_top, ilay_bot
  Integer(Kind=jpim) :: icld_type(nprofiles)
  Logical            :: ll_convective, ll_maritime

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',0,ZHOOK_HANDLE)

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

  Call Rttov_Nullify_Prof (nprofiles, profiles)
  Call Rttov_Nullify_Prof (nprofiles, profiles_tl)

  errorstatus  = 0

  Nullify(coef_pt)
  coef_pt          => coef(ksat)

  ! Level index ranges
  ilev_top = ntoplevels+1
  ilev_bot = ntoplevels+nlevels

  ! Layer index ranges
  ilay_top = ntoplevels+1
  ilay_bot = ntoplevels+nlevels-1

  !  The terms "constant" and "variable" are employed here in the sense used 
  !  in variational analysis, i.e. an input variable is a parameter with
  !  respect to which a gradient will be calculated in the associated
  !  tangent linear (TL) and adjoint (AD) routines. 

  If (  .Not. ec_opts%linterp .And. coef_pt % coef % nlevels /= nlevels) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of input levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%coef%id_platform,coef_pt%coef%id_sat,coef_pt%coef%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

    Return
  End If

  Call rttov_ec_setopts(coef_pt, ec_opts, opts)

  ! Associate profiles for general upper air data
  !------------------------------------------------

  Do j = 1, nprofiles
     profiles(j) % p   => p__p  (:,j)
     profiles(j) % t   => p__t  (:,j)
     profiles(j) % q   => p__q  (:,j)
     profiles(j) % o3  => p__o3 (:,j)
     profiles(j) % clw => p__clw(:,j)
     profiles_tl(j) % p   => p_tl__p  (:,j)
     profiles_tl(j) % t   => p_tl__t  (:,j)
     profiles_tl(j) % q   => p_tl__q  (:,j)
     profiles_tl(j) % o3  => p_tl__o3 (:,j)
     profiles_tl(j) % clw => p_tl__clw(:,j)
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

      profiles_tl(j) % cloud    => p_tl__cloud(:,:,j)
      profiles_tl(j) % cfrac    => p_tl__cfrac(:,j)
      profiles_tl(j) % icede    => p_tl__icede(:,j)
      profiles_tl(j) % idg = ice_diameter_scheme
      profiles_tl(j) % ish = ice_optical_properties_scheme   
    End Do
  End If

  If( opts % rt_ir % co2_data ) Then
    ! Note that RTTOV uses the reference profile provided
    ! in the coefficient file in cases where the coefficient 
    ! file expects a certain trace gas as input, but it
    ! is not provided.
    Do j = 1, nprofiles
       profiles(j) % co2 => p__co2(:,j)
       profiles_tl(j) % co2 => p_tl__co2(:,j)
    End Do
  Endif
  If( opts % rt_ir % n2o_data ) Then
    Do j = 1, nprofiles
       profiles(j) % n2o => p__n2o(:,j)
       profiles_tl(j) % n2o => p_tl__n2o(:,j)
    End Do
  Endif
  If( opts % rt_ir % ch4_data ) Then
    Do j = 1, nprofiles
       profiles(j) % ch4 => p__ch4(:,j)
       profiles_tl(j) % ch4 => p_tl__ch4(:,j)
    End Do
  Endif
  If( opts % rt_ir % co_data ) Then
    Do j = 1, nprofiles
       profiles(j) % co => p__co(:,j)
       profiles_tl(j) % co => p_tl__co(:,j)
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

       Where( pcldi2(:,j) > min_ice_cloud )
         profiles(j) % cloud(6,ilay_top:ilay_bot) = pcldi2(:,j)
           End Where

       ! Cloud fraction
       pclfraca(:,j) = (pav(1:nlevels-1,ipav%a,j)+pav(2:nlevels,ipav%a,j))/2._JPRB
       pclfrac2(:,j) = pclfraca(:,j)
       where(pclfraca(:,j) > 1.0_JPRB) pclfrac2(:,j) = 1.0_JPRB
       where(pclfraca(:,j) < 0.0_JPRB) pclfrac2(:,j) = 0.0_JPRB

       Where((pcldl2(:,j) > min_liquid_cloud .or. pcldi2(:,j) > min_ice_cloud) .and. pclfrac2(:,j) > min_cfrac) ! SM
         profiles(j) % cfrac(ilay_top:ilay_bot) = pclfrac2(:,j)
       End Where

     End If

     ! Other gases

     If( opts % rt_ir % co2_data) Then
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
     profiles(j) % skin % watertype  = watertype_ocean_water    ! Ignore freshwater for now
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
     profiles(j) % snow_frac      = 0.0_JPRB           ! Not used
     profiles(j) % soil_moisture  = RMDI               ! Not used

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

  ! TL...

  Do j = 1, nprofiles

     profiles_tl(j) % date = (/0,0,0/)      ! Not currently used by RTTOV
     profiles_tl(j) % time = (/0,0,0/)      ! Not currently used by RTTOV

     profiles_tl(j) % nlevels = nlevels + ntoplevels
     profiles_tl(j) % nlayers = profiles_tl(j) % nlevels - 1

     profiles_tl(j) % p(ilev_top:ilev_bot) = ppres_tl(:,j)
     profiles_tl(j) % t(ilev_top:ilev_bot) = pav_tl(:,ipav%t,j)
     profiles_tl(j) % q(ilev_top:ilev_bot) = pav_tl(:,ipav%q,j) * q_mixratio_to_ppmv
     Where( pav(:,ipav%o3,j) * o3_mixratio_to_ppmv >= 2._JPRB*o3min)
       profiles_tl(j) % o3(ilev_top:ilev_bot) = pav_tl(:,ipav%o3,j) * o3_mixratio_to_ppmv
     ElseWhere
       profiles_tl(j) % o3(ilev_top:ilev_bot) = 0.0_JPRB
     End Where
     Where( pav(:,ipav%l,j) > clwmin)
       profiles_tl(j) % clw(ilev_top:ilev_bot) = pav_tl(:,ipav%l,j)
     ElseWhere
       profiles_tl(j) % clw(ilev_top:ilev_bot) = 0.0_JPRB
     End Where

     ! Clouds (note these are layer quantities, so take average of two levels)

     If ( opts % rt_ir % addclouds ) Then
       profiles_tl(j) % cloud = 0.0_JPRB
       profiles_tl(j) % cfrac = 0.0_JPRB
       profiles_tl(j) % icede = 0.0_JPRB

       ! Liquid clouds
       pcldl_tl(:,j) = pmr2dens * ( &
            &       pav_tl(:,ipav%l,j)* ppres(:,j)/pav(:,ipav%t,j) + &
            &       pav(:,ipav%l,j) * ppres_tl(:,j)/pav(:,ipav%t,j) - &
            &       pav(:,ipav%l,j) * ppres(:,j)/pav(:,ipav%t,j)**2 * pav_tl(:,ipav%t,j) )
       pcldl2_tl(:,j) = (pcldl_tl(1:nlevels-1,j)+pcldl_tl(2:nlevels,j))/2._JPRB

       Where(pcldl2(:,j) > min_liquid_cloud)
         profiles_tl(j) % cloud(icld_type(j),ilay_top:ilay_bot) = pcldl2_tl(:,j)
             End Where

       ! Cirrus/ice clouds
       pcldi_tl(:,j) = pmr2dens * ( &
            &       pav_tl(:,ipav%i,j)* ppres(:,j)/pav(:,ipav%t,j) + &
            &       pav(:,ipav%i,j) * ppres_tl(:,j)/pav(:,ipav%t,j) - &
            &       pav(:,ipav%i,j) * ppres(:,j)/pav(:,ipav%t,j)**2 * pav_tl(:,ipav%t,j) )
       pcldi2_tl(:,j) = (pcldi_tl(1:nlevels-1,j)+pcldi_tl(2:nlevels,j))/2._JPRB

       Where(pcldi2(:,j) > min_ice_cloud)
         profiles_tl(j) % cloud(6,ilay_top:ilay_bot) = pcldi2_tl(:,j)
       End Where

       ! Cloud fraction
       pclfraca_tl(:,j) = (pav_tl(1:nlevels-1,ipav%a,j)+pav_tl(2:nlevels,ipav%a,j))/2._JPRB
       pclfrac2_tl(:,j) = pclfraca_tl(:,j)
       where(pclfraca(:,j) > 1.0_JPRB) pclfrac2_tl(:,j) = 0.0_JPRB
       where(pclfraca(:,j) < 0.0_JPRB) pclfrac2_tl(:,j) = 0.0_JPRB

       Where((pcldl2(:,j) > min_liquid_cloud .or. pcldi2(:,j) > min_ice_cloud) .and. pclfrac2(:,j) > min_cfrac) ! SM
         profiles_tl(j) % cfrac(ilay_top:ilay_bot) = pclfrac2_tl(:,j)
       End Where

     End If

     ! Other gases

     If( opts % rt_ir % co2_data) Then
       profiles_tl(j) % co2(ilev_top:ilev_bot) = pav_tl(:,ipav%co2,j) * co2_mixratio_to_ppmv
       Where( pav(:,ipav%co2,j) * co2_mixratio_to_ppmv < 2._JPRB*co2min) &
        &     profiles_tl(j) % co2(ilev_top:ilev_bot) = 0.0_JPRB
     Endif

     If( opts % rt_ir % n2o_data) Then
       profiles_tl(j) % n2o(ilev_top:ilev_bot) = pav_tl(:,ipav%n2o,j) * n2o_mixratio_to_ppmv
       Where( pav(:,ipav%n2o,j) * n2o_mixratio_to_ppmv < 2._JPRB*n2omin) &
        &     profiles_tl(j) % n2o(ilev_top:ilev_bot) = 0.0_JPRB
     Endif

     If( opts % rt_ir % ch4_data) Then
       profiles_tl(j) % ch4(ilev_top:ilev_bot) = pav_tl(:,ipav%ch4,j) * ch4_mixratio_to_ppmv
       Where( pav(:,ipav%ch4,j) * ch4_mixratio_to_ppmv < 2._JPRB*ch4min) &
        &     profiles_tl(j) % ch4(ilev_top:ilev_bot) = 0.0_JPRB
     Endif

     If( opts % rt_ir % co_data) Then
       profiles_tl(j) % co(ilev_top:ilev_bot) = pav_tl(:,ipav%co,j) * co_mixratio_to_ppmv
       Where( pav(:,ipav%co,j) * co_mixratio_to_ppmv < 2._JPRB*comin) &
        &     profiles_tl(j) % co(ilev_top:ilev_bot) = 0.0_JPRB
     Endif

     ! Fill surface data
     
     profiles_tl(j) % s2m % t = pt2m_tl(j)
     profiles_tl(j) % s2m % q = pq2m_tl(j) * q_mixratio_to_ppmv
     profiles_tl(j) % s2m % p = ppsurf_tl(j)
     profiles_tl(j) % s2m % u = pu10m_tl(j)
     profiles_tl(j) % s2m % v = pv10m_tl(j)
     profiles_tl(j) % s2m % o = pav_tl(nlevels,ipav%o3,j) * o3_mixratio_to_ppmv ! doesn't seem to be used 
     profiles_tl(j) % s2m % o = 0.0_JPRB

     profiles_tl(j) % skin % t = ptskin_tl(j)
     profiles_tl(j) % skin % fastem(1)  = 0.0_JPRB
     profiles_tl(j) % skin % fastem(2)  = 0.0_JPRB
     profiles_tl(j) % skin % fastem(3)  = 0.0_JPRB
     profiles_tl(j) % skin % fastem(4)  = 0.0_JPRB
     profiles_tl(j) % skin % fastem(5)  = 0.0_JPRB
     profiles_tl(j) % skin % surftype   = ksurf(j)
     profiles_tl(j) % skin % watertype  = watertype_ocean_water
     profiles_tl(j) % skin % salinity   = 0.0_JPRB

     ! Fill cloud and other data

     profiles_tl(j) % ctp            = pctp_tl(j)
     profiles_tl(j) % cfraction      = pcfrac_tl(j)

     profiles_tl(j) % zenangle       = 0.0_JPRB
     profiles_tl(j) % azangle        = 0.0_JPRB

     profiles_tl(j) % latitude       = 0.0_JPRB
     profiles_tl(j) % longitude      = 0.0_JPRB
     profiles_tl(j) % elevation      = 0.0_JPRB   ! km
     profiles_tl(j) % snow_frac      = 0.0_JPRB               ! Not used
     profiles_tl(j) % soil_moisture  = 0.0_JPRB               ! Not used

     ! For Zeeman calculations only - needs to be done properly
     profiles_tl(j) % be             = 0.0_JPRB   ! gauss
     profiles_tl(j) % cosbk          = 0.0_JPRB

  End Do

  If ( ntoplevels > 0 ) Then
    Do j = 1, nprofiles
      profiles_tl(j) % p(1:ntoplevels) = 0.0_JPRB

      id = coef_pt % coef % fmv_gas_pos(gas_id_mixed)
      profiles_tl(j) % t(1:ntoplevels) = 0.0_JPRB

      id = coef_pt % coef % fmv_gas_pos(gas_id_watervapour)
      profiles_tl(j) % q(1:ntoplevels) = 0.0_JPRB

      id = coef_pt % coef % fmv_gas_pos(gas_id_ozone)
      profiles_tl(j) % o3(1:ntoplevels) = 0.0_JPRB

      If( opts % rt_ir % co2_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_co2)
        profiles_tl(j) % co2(1:ntoplevels) = 0.0_JPRB
      EndIf
      If( opts % rt_ir % n2o_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_n2o)
        profiles_tl(j) % n2o(1:ntoplevels) = 0.0_JPRB
      EndIf
      If( opts % rt_ir % ch4_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_ch4)
        profiles_tl(j) % ch4(1:ntoplevels) = 0.0_JPRB
      EndIf
      If( opts % rt_ir % co_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_co)
        profiles_tl(j) % co(1:ntoplevels) = 0.0_JPRB
      EndIf
    End Do
  EndIf


  transmission % tau_total       => t__tau_total
  transmission % tau_levels      => t__tau_levels
  transmission_tl % tau_total    => t_tl__tau_total
  transmission_tl % tau_levels   => t_tl__tau_levels

  radiancedata % clear       => r__clear
  radiancedata % cloudy      => r__cloudy
  radiancedata % total       => r__total
  radiancedata % bt          => r__bt
  radiancedata % bt_clear    => r__bt_clear
  radiancedata % overcast    => r__overcast
  radiancedata % refl_clear  => r__refl_clear
  radiancedata % refl        => r__refl
  radiancedata_tl % clear    => r_tl__clear
  radiancedata_tl % cloudy   => r_tl__cloudy
  radiancedata_tl % total    => r_tl__total
  radiancedata_tl % bt       => r_tl__bt
  radiancedata_tl % bt_clear => r_tl__bt_clear
  radiancedata_tl % overcast => r_tl__overcast
  radiancedata_tl % refl_clear  => r__refl_clear
  radiancedata_tl % refl        => r__refl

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
     If( emissivity_in(j) > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity_in(j) < .01_JPRB ) calcemis(j) = .true.
!     chanprof(j) % chan = channels(j)
!     chanprof(j) % prof = lprofiles(j)
     emissivity(j) % emis_in = emissivity_in(j)
     emissivity_tl(j)% emis_in = emissivity_in_tl(j)
  End Do

  itid = oml_my_thread()

  call rttov_tl( &
      & errorstatus,     &! out
      & chanprof,        &! in
      & opts,            &! in
      & profiles,        &! in 
      & profiles_tl,     &! in 
      & coef_pt,         &! in
      & transmission,    &! inout
      & transmission_tl, &! inout
      & radiancedata,    &! inout 
      & radiancedata_tl, &! inout 
      & calcemis = calcemis,             &! in
      & emissivity = emissivity,         &! inout
      & emissivity_tl = emissivity_tl)    ! inout

  ! Prepare output

  ptbclr    = radiancedata % bt_clear
  ptbclr_tl = radiancedata_tl % bt_clear
  ptbtot    = radiancedata % bt
  ptbtot_tl = radiancedata_tl % bt

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_TL
