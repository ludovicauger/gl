!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC_AD( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels, ntoplevels, &
     & channels, lprofiles,                                          &
     & ppres,   pav,   pt2m, pq2m, ppsurf, pu10m, pv10m,                  &
     & pctp, pcfrac, ptskin, ksurf, emissivity,                           &
     & ppres_ad, pav_ad, pt2m_ad, pq2m_ad, ppsurf_ad, pu10m_ad, pv10m_ad, &
     & pctp_ad, pcfrac_ad, ptskin_ad, emissivity_ad,                      &
     & pzenith, pazimuth, psolzenith, psolazimuth,                   &
     & plat, plon, porog,                                            &
     & lcloud, linterp, ltracer,                                     &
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
!        07/11/2012  Nullify profiles (P.Marguinaud)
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
     & errorstatus_warning ,&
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
    & rttov_chanprof,     &
    & rttov_options 

  USE MOD_CPARAM, ONLY : &
  & coef     ,   &! Combined coefficients
  & default_ocean_salinity     

  Use rttov_ec_traj, only : &
    & traj, traj_ad
! traj and traj_ad are thread private, so we need to add an OpenMP directive prefix,
! in order for xlf_wrap to enable -qsmp=omp
!$

  !
  Use parkind1, Only : jpim     ,jprb
  USE YOMANCS  , ONLY : RMDI

  IMPLICIT NONE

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

  ! Array  arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: lprofiles(nchannels)! Profile indices
  Real(Kind=jprb)    , INTENT(in) :: ppres(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav(:,:,:)! Atmosp. profile variables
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
  Real(Kind=jprb) , INTENT(inout) :: pav_ad(:,:,:)! Atmosp. profile variables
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

  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation
  LOGICAL, DIMENSION(4), INTENT(in) :: ltracer   ! switch for tracers

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: emissivity_ad(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 

  Real(Kind=jprb) , INTENT(inout) :: ptb(nchannels)! brightness temperatures (K)
  Real(Kind=jprb) , INTENT(in)    :: ptb_ad(nchannels)! brightness temperatures (K)

  Real(Kind=jprb) , OPTIONAL, INTENT(in) :: pcape(nprofiles)  ! CAPE [J/kg]

! Local variables:

  Type( rttov_coefs ), pointer  :: coef_pt          ! combined coefficients 

  Type(profile_type)          :: profiles(nprofiles)
  Type(radiance_type)         :: radiance
  Type(transmission_type)     :: transmission
  Type(profile_type)          :: profiles_ad(nprofiles)
  Type(radiance_type)         :: radiance_ad
  Type(transmission_type)     :: transmission_ad
  Type(rttov_chanprof)        :: chanprof(nchannels)
  Type(rttov_options)         :: opts 

  Integer(Kind=jpim) :: j

  Character (len=80) :: errMessage  
  Character (len=11)  :: NameOfRoutine = 'rttov_ec_ad'

  Logical :: calcemis  (nchannels)

  Real(Kind=jprb) :: emissivity_out(nchannels)!  output surface emissivities
  Real(Kind=jprb) :: emissivity_out_ad(nchannels)!  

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
  Real(Kind=jprb), target :: p__cfrac (ncldtyp, nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p_ad__cloud (ncldtyp, nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p_ad__cfrac (ncldtyp, nlevels+ntoplevels-1, nprofiles)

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
  Real(Kind=jprb), target :: r__reflclear        (nchannels)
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
  Real(Kind=jprb), target :: r_ad__reflclear        (nchannels)

  Real(Kind=jprb)        :: pcldl(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldl2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pcldl2_ad(nlevels-1,nprofiles)

  Real(Kind=jprb)        :: pcldi(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcldi2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pcldi2_ad(nlevels-1,nprofiles)

  Real(Kind=jprb)        :: pclfrac2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pclfrac2_ad(nlevels-1,nprofiles)

  Integer(Kind=jpim) :: n
  Integer(Kind=jpim) :: id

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
  emissivity_ad(:) = 0.0_JPRB
  emissivity_out_ad(:) = 0.0_JPRB

  !  The terms "constant" and "variable" are employed here in the sense used 
  !  in variational analysis, i.e. an input variable is a parameter with
  !  respect to which a gradient will be calculated in the associated
  !  tangent linear (TL) and adjoint (AD) routines. 
  !

  If ( .Not. linterp .And. coef_pt % coef % nlevels /= nlevels ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of input levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%coef%id_platform,coef_pt%coef%id_sat,coef_pt%coef%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_AD',1,ZHOOK_HANDLE)

    Return
  End If

  Call rttov_ec_setopts(coef_pt, lcloud, linterp, ltracer, opts)
  opts % switchrad = .true.  ! for adjoint only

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

  If ( opts % addclouds ) Then
    Do j = 1, nprofiles
      profiles(j) % cloud    => p__cloud(:,:,j)
      profiles(j) % cfrac    => p__cfrac(:,:,j)
      profiles(j) % idg = 2   ! IW -> eff diameter using Wyser (2003)
      profiles(j) % ish = 2   ! Ice crystal shape: Aggregates

      profiles_ad(j) % cloud    => p_ad__cloud(:,:,j)
      profiles_ad(j) % cfrac    => p_ad__cfrac(:,:,j)
      profiles_ad(j) % idg = 2! IW -> eff diameter using Wyser (2003)
      profiles_ad(j) % ish = 2! Ice crystal shape: Aggregates
    End Do
  End If

  If( opts % co2_data ) Then
    Do j = 1, nprofiles
       profiles(j) % co2 => p__co2(:,j)
       profiles_ad(j) % co2 => p_ad__co2(:,j)
    End Do
  Endif
  If( opts % n2o_data ) Then
    Do j = 1, nprofiles
       profiles(j) % n2o => p__n2o(:,j)
       profiles_ad(j) % n2o => p_ad__n2o(:,j)
    End Do
  Endif
  If( opts % ch4_data ) Then
    Do j = 1, nprofiles
       profiles(j) % ch4 => p__ch4(:,j)
       profiles_ad(j) % ch4 => p_ad__ch4(:,j)
    End Do
  Endif
  If( opts % co_data ) Then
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

     profiles(j) % p(ntoplevels+1:nlevels+ntoplevels) = ppres(:,j)
     profiles(j) % t(ntoplevels+1:nlevels+ntoplevels) = pav(:,1,j)
     profiles(j) % q(ntoplevels+1:nlevels+ntoplevels) = pav(:,2,j) * q_mixratio_to_ppmv
     profiles(j) % o3(ntoplevels+1:nlevels+ntoplevels) = pav(:,3,j) * o3_mixratio_to_ppmv
     Where(profiles(j) % o3(ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*o3min) &
      &     profiles(j) % o3(ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*o3min

     Where( pav(:,4,j) > clwmin)
       profiles(j) % clw(ntoplevels+1:nlevels+ntoplevels) = pav(:,4,j)
     ElseWhere
       profiles(j) % clw(ntoplevels+1:nlevels+ntoplevels) = clwmin
     End Where

     ! Clouds (note these are layer quantities, so take average of two levels)

     If ( opts % addclouds ) Then
       profiles(j) % cloud = 0.0_JPRB
       profiles(j) % cfrac = 0.0_JPRB

       ! Liquid clouds

       pcldl(:,j) = (pav(:,4,j) * ppres(:,j) *100._JPRB * rm)/&
          &       (rgp * pav(:,1,j))*1000._JPRB
       pcldl2(:,j) = (pcldl(1:nlevels-1,j)+pcldl(2:nlevels,j))/2._JPRB
       pclfrac2(:,j) = Max(0._JPRB,Min(1._JPRB,&
          &         (pav(1:nlevels-1,6,j)+pav(2:nlevels,6,j))/2._JPRB))

       If (present(pcape)) then 
         ! Cloud type assignment dependent on CAPE, if available as argument.
         ! Convective clouds (if CAPE larger than 250 J.kg^-1)
         If (pcape(j) > 250._JPRB) then
           If(ksurf(j) == 1)Then
             ! Maritime cumulus
             Where(pcldl2(:,j) > 1.0E-10_JPRB) 
               profiles(j) % cloud(5,ntoplevels+1:nlevels+ntoplevels-1) = pcldl2(:,j)
               profiles(j) % cfrac(5,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
             End Where
           Else
             ! Continental cumulus
             Where(pcldl2(:,j) > 1.0E-10_JPRB)
               profiles(j) % cloud(3,ntoplevels+1:nlevels+ntoplevels) = pcldl2(:,j)
               profiles(j) % cfrac(3,ntoplevels+1:nlevels+ntoplevels) = pclfrac2(:,j)
             End Where
           End If
         Else
         ! Stratiform clouds
           If(ksurf(j) == 1)Then
             ! Maritime stratus
             Where(pcldl2(:,j) > 1.0E-10_JPRB) 
               profiles(j) % cloud(2,ntoplevels+1:nlevels+ntoplevels-1) = pcldl2(:,j)
               profiles(j) % cfrac(2,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
             End Where
           Else
             ! Continental stratus
             Where(pcldl2(:,j) > 1.0E-10_JPRB)
               profiles(j) % cloud(1,ntoplevels+1:nlevels+ntoplevels) = pcldl2(:,j)
               profiles(j) % cfrac(1,ntoplevels+1:nlevels+ntoplevels) = pclfrac2(:,j)
             End Where
           End If
         End If

       Else

         ! Otherwise assume stratus-type by default.
         If(ksurf(j) == 1)Then
           ! Maritime stratus
           Where(pcldl2(:,j) > 1.0E-10_JPRB) 
             profiles(j) % cloud(2,ntoplevels+1:nlevels+ntoplevels-1) = pcldl2(:,j)
             profiles(j) % cfrac(2,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
           End Where
         Else
           ! Continental stratus
           Where(pcldl2(:,j) > 1.0E-10_JPRB)
             profiles(j) % cloud(1,ntoplevels+1:nlevels+ntoplevels) = pcldl2(:,j)
             profiles(j) % cfrac(1,ntoplevels+1:nlevels+ntoplevels) = pclfrac2(:,j)
           End Where
         End If

       End If

       ! Cirrus

       pcldi(:,j) = (pav(:,5,j) * ppres(:,j) *100._JPRB * rm)/&
          &       (rgp * pav(:,1,j))*1000._JPRB
       pcldi2(:,j) = (pcldi(1:nlevels-1,j)+pcldi(2:nlevels,j))/2._JPRB

       Where( pcldi2(:,j) > 1.0E-10_JPRB )
         profiles(j) % cloud(6,ntoplevels+1:nlevels+ntoplevels) = pcldi2(:,j)
         profiles(j) % cfrac(6,ntoplevels+1:nlevels+ntoplevels) = pclfrac2(:,j)
       End Where
     End If

     ! Other gases

     If( opts % co2_data) Then
       If(ltracer(1)) Then
         profiles(j) % co2(ntoplevels+1:nlevels+ntoplevels) = pav(:,7,j) * co2_mixratio_to_ppmv
         Where( profiles(j) % co2(ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*co2min) &
          &     profiles(j) % co2(ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*co2min
       ElseIf( coef_pt % coef % nco2 > 0) Then
         If(.not.linterp) Then
           n = coef_pt % coef % fmv_gas_pos(gas_id_co2)
           profiles(j) % co2  (:) = coef_pt % coef % ref_prfl_mr(:,n)
         Endif
       Endif
     Endif

     If( opts % n2o_data) Then
       profiles(j) % n2o(ntoplevels+1:nlevels+ntoplevels) = pav(:,8,j) * n2o_mixratio_to_ppmv
       Where( profiles(j) % n2o(ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*n2omin) &
        &     profiles(j) % n2o(ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*n2omin
     Endif

     If( opts % ch4_data) Then
       profiles(j) % ch4(ntoplevels+1:nlevels+ntoplevels) = pav(:,9,j) * ch4_mixratio_to_ppmv
       Where( profiles(j) % ch4(ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*ch4min) &
        &     profiles(j) % ch4(ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*ch4min
     Endif

     If( opts % co_data) Then
       profiles(j) % co(ntoplevels+1:nlevels+ntoplevels) = pav(:,10,j) * co_mixratio_to_ppmv
       Where( profiles(j) % co(ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*comin) &
        &     profiles(j) % co(ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*comin
     Endif

     ! Fill surface data

     profiles(j) % s2m % t = pt2m(j)
     profiles(j) % s2m % q = pq2m(j) * q_mixratio_to_ppmv
     profiles(j) % s2m % p = ppsurf(j)
     profiles(j) % s2m % u = pu10m(j)
     profiles(j) % s2m % v = pv10m(j)
     profiles(j) % s2m % o = pav(nlevels,3,j) * o3_mixratio_to_ppmv ! doesn't seem to be used 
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
     profiles(j) % snow_frac      = RMDI              ! Not used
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

      If( opts % co2_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_co2)
        profiles(j) % co2(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)
      EndIf
      If( opts % n2o_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_n2o)
        profiles(j) % n2o(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)
      EndIf
      If( opts % ch4_data) Then
        id = coef_pt % coef % fmv_gas_pos(gas_id_ch4)
        profiles(j) % ch4(1:ntoplevels) = coef_pt % coef % ref_prfl_mr(1:ntoplevels,id)
      EndIf
      If( opts % co_data) Then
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

     If ( lcloud ) Then
       profiles_ad(j) % cloud = 0.0_JPRB
       profiles_ad(j) % cfrac = 0.0_JPRB
     Endif

     If( opts % co2_data) Then
       profiles_ad(j) % co2  (:) = 0.0_JPRB
     Endif

     If( opts % n2o_data) Then
       profiles_ad(j) % n2o  (:) = 0.0_JPRB
     Endif

     If( opts % ch4_data) Then
       profiles_ad(j) % ch4  (:) = 0.0_JPRB
     Endif

     If( opts % co_data) Then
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

  radiance % clear       => r__clear
  radiance % cloudy      => r__cloudy
  radiance % total       => r__total
  radiance % bt          => r__bt
  radiance % bt_clear    => r__bt_clear
  radiance % upclear     => r__upclear
  radiance % dnclear     => r__dnclear
  radiance % reflclear   => r__reflclear
  radiance % overcast    => r__overcast
  radiance % up          => r__up
  radiance % down        => r__down
  radiance % surf        => r__surf
  radiance_ad % clear    => r_ad__clear
  radiance_ad % cloudy   => r_ad__cloudy
  radiance_ad % total    => r_ad__total
  radiance_ad % bt       => r_ad__bt
  radiance_ad % bt_clear => r_ad__bt_clear
  radiance_ad % upclear  => r_ad__upclear
  radiance_ad % dnclear  => r_ad__dnclear
  radiance_ad % reflclear=> r_ad__reflclear
  radiance_ad % overcast => r_ad__overcast

  ! Further preparations
  !-----------------------------------------

  Do j = 1,nchannels
     calcemis(j) = .false.
     If( emissivity(j)  > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity(j)  < .01_JPRB ) calcemis(j) = .true.
     chanprof(j) % chan = channels(j)
     chanprof(j) % prof = lprofiles(j)
  End Do

  radiance_ad % clear    = 0.0_JPRB
  radiance_ad % cloudy   = 0.0_JPRB
  radiance_ad % total    = 0.0_JPRB
  radiance_ad % bt       = ptb_ad     ! Others ignored 
  radiance_ad % bt_clear = 0.0_JPRB   ! by RTTOV
  radiance_ad % upclear  = 0.0_JPRB
  radiance_ad % dnclear  = 0.0_JPRB
  radiance_ad % reflclear= 0.0_JPRB
  radiance_ad % overcast = 0.0_JPRB

  transmission_ad % tau_total  = 0.0_JPRB
  transmission_ad % tau_levels = 0.0_JPRB

  call rttov_ad( &
      & errorstatus,     &! out
      & chanprof,        &! in
      & opts,            &! in
      & profiles,        &! in 
      & profiles_ad,     &! inout 
      & coef_pt,         &! in
      & calcemis,        &! in
      & emissivity,      &! in 
      & emissivity_ad,   &! inout
      & emissivity_out,    &! out 
      & emissivity_out_ad, &! inout
      & transmission,    &! inout
      & transmission_ad, &! inout
      & radiance,        &! inout 
      & radiance_ad,     &! inout 
      & traj,            &! inout 
      & traj_ad )         ! inout 

  ptb = radiance % bt

  pclfrac2_ad =0.0_JPRB

  Do j = 1, nprofiles

     ! AD: Fill upper air data

     If ( opts % addclouds ) Then

       If (present(pcape)) then 
         ! Cloud type assignment dependent on CAPE, if available as argument.
         ! Convective clouds (if CAPE larger than 250 J.kg^-1)
         If (pcape(j) > 250._JPRB) then
           If(ksurf(j) == 1)Then
             ! Maritime cumulus
             Where(pcldl2(:,j) > 1.0E-10_JPRB)
               pclfrac2_ad(:,j) = profiles_ad(j) % cfrac(5,ntoplevels+1:nlevels+ntoplevels-1)
               pcldl2_ad(:,j)   = profiles_ad(j) % cloud(5,ntoplevels+1:nlevels+ntoplevels-1)
             End Where
           Else
             ! Continental cumulus
             Where(pcldl2(:,j) > 1.0E-10_JPRB)
               pclfrac2_ad(:,j) = profiles_ad(j) % cfrac(3,ntoplevels+1:nlevels+ntoplevels-1)
               pcldl2_ad(:,j)   = profiles_ad(j) % cloud(3,ntoplevels+1:nlevels+ntoplevels-1)
             End Where
           End If
         Else
           If(ksurf(j) == 1)Then
             ! Maritime stratus
             Where(pcldl2(:,j) > 1.0E-10_JPRB)
               pclfrac2_ad(:,j) = profiles_ad(j) % cfrac(2,ntoplevels+1:nlevels+ntoplevels-1)
               pcldl2_ad(:,j)   = profiles_ad(j) % cloud(2,ntoplevels+1:nlevels+ntoplevels-1)
             End Where
           Else
             ! Continental stratus
             Where(pcldl2(:,j) > 1.0E-10_JPRB)
               pclfrac2_ad(:,j) = profiles_ad(j) % cfrac(1,ntoplevels+1:nlevels+ntoplevels-1)
               pcldl2_ad(:,j)   = profiles_ad(j) % cloud(1,ntoplevels+1:nlevels+ntoplevels-1)
             End Where
           End If
         End If

       Else
  
         ! Otherwise assume stratus-type by default.
         If(ksurf(j) == 1)Then
           ! Maritime stratus
           Where(pcldl2(:,j) > 1.0E-10_JPRB)
             pclfrac2_ad(:,j) = profiles_ad(j) % cfrac(2,ntoplevels+1:nlevels+ntoplevels-1)
             pcldl2_ad(:,j)   = profiles_ad(j) % cloud(2,ntoplevels+1:nlevels+ntoplevels-1)
           End Where
         Else
           ! Continental stratus
           Where(pcldl2(:,j) > 1.0E-10_JPRB)
             pclfrac2_ad(:,j) = profiles_ad(j) % cfrac(1,ntoplevels+1:nlevels+ntoplevels-1)
             pcldl2_ad(:,j)   = profiles_ad(j) % cloud(1,ntoplevels+1:nlevels+ntoplevels-1)
           End Where
         End If

       End If

       pav_ad(1:nlevels-1,4,j) = pav_ad(1:nlevels-1,4,j) + pcldl2_ad(:,j)/2._JPRB * &
        &  100000._JPRB * rm/rgp * ppres(:,j)/pav(:,1,j)
       pav_ad(2:nlevels,4,j) = pav_ad(2:nlevels,4,j) + pcldl2_ad(:,j)/2._JPRB * &
        &  100000._JPRB * rm/rgp * ppres(:,j)/pav(:,1,j)
       ppres_ad(:,j) = ppres_ad(:,j) + &
        &  pcldl2_ad(:,j) * 100000._JPRB * rm/rgp * &
        &  pav(:,4,j)/pav(:,1,j)
       pav_ad(:,1,j) = pav_ad(:,1,j) - &
        &  pcldl2_ad(:,j) * 100000._JPRB * rm/rgp * &
        &  pav(:,4,j) * ppres(:,j)/pav(:,1,j)**2

       ! Cirrus

       Where(pcldi2(:,j) > 1.0E-10_JPRB)
         pclfrac2_ad(:,j) = pclfrac2_ad(:,j) + &
          &   profiles_ad(j) % cfrac(1,ntoplevels+1:nlevels+ntoplevels-1)
         pcldi2_ad(:,j) = profiles_ad(j) % cloud(6,ntoplevels+1:nlevels+ntoplevels-1)
       End Where

       Where(     (pav(1:nlevels-1,6,j)+pav(2:nlevels,6,j))/2._JPRB <= 1._JPRB &
        &    .AND.(pav(1:nlevels-1,6,j)+pav(2:nlevels,6,j))/2._JPRB >= 0._JPRB )
          pav_ad(1:nlevels-1,6,j) = pav_ad(1:nlevels-1,6,j) &
                  &          + pclfrac2_ad(:,j)/2._JPRB
          pav_ad(2:nlevels,6,j)   = pav_ad(2:nlevels,6,j)   &
                  &          + pclfrac2_ad(:,j)/2._JPRB
       End Where

       pav_ad(1:nlevels-1,4,j) = pav_ad(1:nlevels-1,4,j) + pcldi2_ad(:,j)/2._JPRB * &
        &  100000._JPRB * rm/rgp * ppres(:,j)/pav(:,1,j)
       pav_ad(2:nlevels,4,j) = pav_ad(2:nlevels,4,j) + pcldi2_ad(:,j)/2._JPRB * &
        &  100000._JPRB * rm/rgp * ppres(:,j)/pav(:,1,j)
       ppres_ad(:,j) = ppres_ad(:,j) + &
        &  pcldi2_ad(:,j) * 100000._JPRB * rm/rgp * &
        &  pav(:,4,j)/pav(:,1,j)
       pav_ad(:,1,j) = pav_ad(:,1,j) - &
        &  pcldi2_ad(:,j) * 100000._JPRB * rm/rgp * &
        &  pav(:,4,j) * ppres(:,j)/pav(:,1,j)**2

     End If

     ppres_ad(:,j) = ppres_ad(:,j) + profiles_ad(j) % p(ntoplevels+1:nlevels+ntoplevels)
     pav_ad(:,1,j) = pav_ad(:,1,j) + profiles_ad(j) % t(ntoplevels+1:nlevels+ntoplevels)
     pav_ad(:,2,j) = pav_ad(:,2,j) + profiles_ad(j) % q(ntoplevels+1:nlevels+ntoplevels)  * q_mixratio_to_ppmv
     Where( pav(:,3,j) * o3_mixratio_to_ppmv >= 2._JPRB*o3min)
       pav_ad(:,3,j) = pav_ad(:,3,j) + profiles_ad(j) % o3(ntoplevels+1:nlevels+ntoplevels) * o3_mixratio_to_ppmv
     End Where
     Where( pav(:,4,j) > clwmin)
       pav_ad(:,4,j) = pav_ad(:,4,j) + profiles_ad(j) % clw(ntoplevels+1:nlevels+ntoplevels) 
     End Where

     ! Other gases

     If( opts % co2_data) Then
       If(ltracer(1)) Then
         Where( pav(:,7,j) * co2_mixratio_to_ppmv > 2._JPRB*co2min )
           pav_ad(:,7,j) = pav_ad(:,7,j) &
            &  + profiles_ad(j) % co2(ntoplevels+1:nlevels+ntoplevels) * co2_mixratio_to_ppmv
         End Where
       Else
         ! do nothing
       Endif
     Endif

     If( opts % n2o_data) Then
       Where( pav(:,8,j) * n2o_mixratio_to_ppmv > 2._JPRB*n2omin )
         pav_ad(:,8,j) = pav_ad(:,8,j) &
          &  + profiles_ad(j) % n2o(ntoplevels+1:nlevels+ntoplevels) * n2o_mixratio_to_ppmv
       End Where
     Endif

     If( opts % ch4_data) Then
       Where( pav(:,9,j) * ch4_mixratio_to_ppmv > 2._JPRB*ch4min )
         pav_ad(:,9,j) = pav_ad(:,9,j) &
          &  + profiles_ad(j) % ch4(ntoplevels+1:nlevels+ntoplevels) * ch4_mixratio_to_ppmv
       End Where
     Endif

     If( opts % co_data) Then
       Where( pav(:,10,j) * co_mixratio_to_ppmv > 2._JPRB*comin )
         pav_ad(:,10,j) = pav_ad(:,10,j) &
          &  + profiles_ad(j) % co(ntoplevels+1:nlevels+ntoplevels) * co_mixratio_to_ppmv
       End Where
     Endif

     ! Fill surface data

     pt2m_ad(j) = pt2m_ad(j) + profiles_ad(j) % s2m % t  
     pq2m_ad(j) = pq2m_ad(j) &
      &  + profiles_ad(j) % s2m % q * q_mixratio_to_ppmv
     ppsurf_ad(j) = ppsurf_ad(j) + profiles_ad(j) % s2m % p 
     pu10m_ad(j) = pu10m_ad(j) + profiles_ad(j) % s2m % u 
     pv10m_ad(j) = pv10m_ad(j) + profiles_ad(j) % s2m % v 
     pav_ad(nlevels,3,j) = pav_ad(nlevels,3,j) &
      &  + profiles_ad(j) % s2m % o * o3_mixratio_to_ppmv 

     ptskin_ad(j) = ptskin_ad(j) + profiles_ad(j) % skin % t  

     ! Fill cloud and other data

     pctp_ad(j) = pctp_ad(j) + profiles_ad(j) % ctp 
     pcfrac_ad(j) = pcfrac_ad(j) + profiles_ad(j) % cfraction 

  End Do

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_AD',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_AD
