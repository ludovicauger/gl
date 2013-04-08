!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels, ntoplevels, &
     & channels, lprofiles,                                          &
     & ppres, pav, pt2m, pq2m, ppsurf, pu10m, pv10m,                 &
     & pctp, pcfrac, ptskin, ksurf, emissivity,                      &
     & pzenith, pazimuth, psolzenith, psolazimuth,                   &
     & plat, plon, porog,                                            &
     & lcloud, linterp,ltracer,                                      &
     & ptbclr, pradclr, ptbtot, pradtot, pradcld, pradcldlev,        &
     & tau, tausfc, lretr_emis_tskin, pobs, pvarout, pcape)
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
!        31/01/2001  More cloud computations. stored in radov (F. Chevallier)
!        6/2/2001    pgrody and knav etc arrays removed from call (R Saunders)
!        18/01/2002  Thread safe (D.Salmond)
!        01/12/2002  Keep compatibility with RTTOV8 (P Brunel)
!        12/05/2004  Allocate arrays automatically - for perfomance (J Hague)
!        17/05/2006  Fix bug in polarisation indexing (N Bormann)
!        16/11/2006  Output surface emissivity (S Kobayashi)
!        24/08/2006  Change input_emissivity dimension to nfrequencies" in
!                    order to match incoming pemis shape (E Sevault)
!        25/08/2006  Extract test/loop for target assigment for NEC (E Sevault)
!        09/08/2007  Revamp for RTTOV-9 (N. Bormann)
!        10/02/2009  Flexible interface for tracers (R. Engelen)
!        08/03/2011  RTTOV-10 and ntoplevels option (N. Bormann)
!        20/07/2011  Update IFS/RTTOV interface (N. Bormann)
!        25/10/2011  Eff. diameter from Wyser (2003) instead of McFarqhar et al. (2003) (P. Lopez)
!                    Added option for CAPE-dependent cloud type definition.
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
     & gas_id_co2,          &
     & gas_id_n2o,          &
     & gas_id_ch4,          &
     & gas_id_co,           &
     & watertype_ocean_water,&
     & ncldtyp,             &
     & rgp,                 &
     & rm,                  &
     & tcosmic,             &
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
    & rttov_coefs        ,&
    & profile_type       ,&
    & transmission_type  ,&
    & radiance_type,      &
    & rttov_chanprof,     &
    & rttov_options       

  USE MOD_CPARAM, ONLY : &
  ! Imported Scalar Variables with intent (in):
  & coef     ,   &! Combined coefficients
  & default_ocean_salinity
   

  Use rttov_ec_traj, only : &
    & traj 
! traj is thread private, so we need to add an OpenMP directive prefix,
! in order for xlf_wrap to enable -qsmp=omp
!$

  !
  Use parkind1, Only : jpim     ,jprb
  USE YOMANCS  , ONLY : RMDI

  IMPLICIT NONE

#include "rttov_calcbt_basic.intfb.h"
#include "rttov_calcrad_basic.intfb.h"
#include "rttov_direct.intfb.h"
#include "rttov_ec_setopts.intfb.h"
#include "rttov_errorreport.intfb.h"
#include "rttov_nullify_prof.intfb.h"


  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim) , INTENT(in) :: nchannels   ! Number of radiances
  Integer(Kind=jpim) , INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim) , INTENT(in) :: nlevels     ! Number of input levels
  Integer(Kind=jpim) , INTENT(in) :: ntoplevels  ! Number of top RTTOV levels
     ! required for extension: The input profile will be extended by ntoplevels
     ! levels with values taken from the reference profiles provided in the 
     ! coefficient file. Useful for cases where the forecast model top is 
     ! significantly below the RTTOV top level.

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
  Real(Kind=jprb) , INTENT(in)    :: ptskin(nprofiles)! Surface skin temperature
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)

  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: plon(nprofiles)   ! Longitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]


  LOGICAL, INTENT(in) :: lcloud      ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation
  LOGICAL, DIMENSION(4), INTENT(in) :: ltracer   ! switch for tracers

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus  !  return flag 

  Real(Kind=jprb) , INTENT(out)   :: ptbclr(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: pradclr(nchannels)! clear radiances (mw/cm-1/ster/sq.m)
  Real(Kind=jprb) , INTENT(out)   :: ptbtot(nchannels)! total brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: pradtot(nchannels)!total radiance mw/m2/sr/cm-1
  Real(Kind=jprb) , INTENT(out)   :: pradcld(nchannels) ! 100% cloudy radiance at given
                                                !   cloud top in mw/m2/sr/cm-1
  REAL(Kind=jprb) , INTENT(out)   :: pradcldlev(nlevels,nchannels) 
    ! 100% cloudy radiance for each level

  REAL(Kind=jprb) , INTENT(out)    :: tau(nlevels,nchannels)  ! transmittance from each 
                                                !   standard pressure level
  Real(Kind=jprb) , INTENT(out)    :: tausfc(nchannels)      ! transmittance from surface
  Real(Kind=jprb) , INTENT(in)     :: pobs(nchannels) !   Observed TB
  Real(Kind=jprb) , INTENT(out)    :: pvarout(4,nchannels)
  Logical, INTENT(in)   :: lretr_emis_tskin  ! switch for emis/tskin retrievals

  Real(Kind=jprb) , OPTIONAL, INTENT(in) :: pcape(nprofiles)  ! CAPE [J/kg]


! Local variables:

  Type( rttov_coefs ), pointer  :: coef_pt    ! combined coefficients 

  Type(profile_type)          :: profiles(nprofiles)
  Type(radiance_type)         :: radiance
  Type(transmission_type)     :: transmission
  Type(rttov_chanprof)        :: chanprof(nchannels)
  Type(rttov_options)         :: opts 

  Integer(Kind=jpim) :: j,ilev, iprof

  Character (len=80) :: errMessage  
  Character (len=8)  :: NameOfRoutine = 'rttov_ec'

  Logical :: calcemis  (nchannels)
  Real(Kind=jprb) :: emissivity_out(nchannels) ! Surface emissivities actually used in RTTOV

  Real(Kind=jprb), target :: p__p   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__t   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__q   (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__o3  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__co2 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__clw (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__co  (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__ch4 (nlevels+ntoplevels,nprofiles)
  Real(Kind=jprb), target :: p__n2o (nlevels+ntoplevels,nprofiles)

! WBDB delete -1 in dimensioning  p__cloud

  Real(Kind=jprb), target :: p__cloud (ncldtyp, nlevels+ntoplevels-1, nprofiles)
  Real(Kind=jprb), target :: p__cfrac (ncldtyp, nlevels+ntoplevels-1, nprofiles)


  Real(Kind=jprb), target :: t__tau_total (nchannels)
  Real(Kind=jprb), target :: t__tau_levels(nlevels+ntoplevels, nchannels)

  Real(Kind=jprb), target :: r__overcast  (nlevels+ntoplevels, nchannels)
  Real(Kind=jprb), target :: r__clear     (nchannels)
  Real(Kind=jprb), target :: r__cloudy    (nchannels)
  Real(Kind=jprb), target :: r__total     (nchannels)
  Real(Kind=jprb), target :: r__bt        (nchannels)
  Real(Kind=jprb), target :: r__bt_clear  (nchannels)
  Real(Kind=jprb), target :: r__upclear   (nchannels)
  Real(Kind=jprb), target :: r__dnclear   (nchannels)
  Real(Kind=jprb), target :: r__reflclear (nchannels)
  Real(Kind=jprb), target :: r__up        (nlevels+ntoplevels-1, nchannels)
  Real(Kind=jprb), target :: r__down      (nlevels+ntoplevels-1, nchannels)
  Real(Kind=jprb), target :: r__surf      (nlevels+ntoplevels-1, nchannels)

  Real(Kind=jprb)        :: pcld(nlevels,nprofiles)
  Real(Kind=jprb)        :: pcld2(nlevels-1,nprofiles)
  Real(Kind=jprb)        :: pclfrac2(nlevels-1,nprofiles)

  Real(Kind=jprb)         :: tbcosmic(nchannels)
  Real(Kind=jprb)         :: radcosmic(nchannels)
  Real(Kind=jprb)         :: radobs(nchannels)
  Real(Kind=jprb)         :: radskin(nchannels)
  Real(Kind=jprb)         :: ee, em, ss, ss1, ss2, em1, em2, rup, rdn, rco, rts, rtb, trans
  Integer(Kind=jpim) :: inearestlev_surf(nprofiles)
  Integer(Kind=jpim) :: n
  Integer(Kind=jpim) :: id

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC',0,ZHOOK_HANDLE)

! Compiler workaround. REK (11-Apr-2012)
#ifdef NECSX
  call rttov_options_default(opts)
#endif

  Call Rttov_Nullify_Prof (nprofiles, profiles)

  errorstatus  = 0

  coef_pt          => coef(ksat)

  If ( .Not. linterp .And. coef_pt % coef % nlevels /= nlevels ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of input levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%coef%id_platform,coef_pt%coef%id_sat,coef_pt%coef%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC',1,ZHOOK_HANDLE)

    Return
  End If

  Call rttov_ec_setopts(coef_pt, lcloud, linterp, ltracer, opts)

  ! Associate profiles for general upper air data
  !------------------------------------------------

  Do j = 1, nprofiles
     profiles(j) % p   => p__p  (:,j)
     profiles(j) % t   => p__t  (:,j)
     profiles(j) % q   => p__q  (:,j)
     profiles(j) % o3  => p__o3 (:,j)
     profiles(j) % clw => p__clw(:,j)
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
    End Do
  End If

  If( opts % co2_data ) Then
    ! Note that RTTOV uses the reference profile provided
    ! in the coefficient file in cases where the coefficient 
    ! file expects a certain trace gas as input, but it
    ! is not provided.
    Do j = 1, nprofiles
       profiles(j) % co2 => p__co2(:,j)
    End Do
  Endif
  If( opts % n2o_data ) Then
    Do j = 1, nprofiles
       profiles(j) % n2o => p__n2o(:,j)
    End Do
  Endif
  If( opts % ch4_data ) Then
    Do j = 1, nprofiles
       profiles(j) % ch4 => p__ch4(:,j)
    End Do
  Endif
  If( opts % co_data ) Then
    Do j = 1, nprofiles
       profiles(j) % co => p__co(:,j)
    End Do
  Endif

  ! Fill profile information: IFS part
  !-----------------------------------------------------

  Do j = 1, nprofiles
     profiles(j) % date = (/-1,1,1/)     ! Not currently used by RTTOV
     profiles(j) % time = (/0,0,0/)      ! Not currently used by RTTOV

     profiles(j) % nlevels = nlevels+ntoplevels 
     profiles(j) % nlayers = profiles(j) % nlevels - 1

     profiles(j) % p(ntoplevels+1:nlevels+ntoplevels) = ppres(:,j)
     profiles(j) % t(ntoplevels+1:nlevels+ntoplevels) = pav(:,1,j)
     profiles(j) % q(ntoplevels+1:nlevels+ntoplevels) = pav(:,2,j) * q_mixratio_to_ppmv
     profiles(j) % o3(ntoplevels+1:nlevels+ntoplevels) = pav(:,3,j) * o3_mixratio_to_ppmv
     ! Reset to 2*o3min ("2*" in order to avoid round-off errors when
     ! RTTOV interpolation is used)
     Where(profiles(j) % o3(ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*o3min) &
      &      profiles(j) % o3 (ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*o3min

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

       pcld(:,j) = (pav(:,4,j) * ppres(:,j) *100._JPRB * rm)/&
          &       (rgp * pav(:,1,j))*1000._JPRB
       pcld2(:,j) = (pcld(1:nlevels-1,j)+pcld(2:nlevels,j))/2._JPRB
       pclfrac2(:,j) = Max(0._JPRB,Min(1._JPRB,&
          &         (pav(1:nlevels-1,6,j)+pav(2:nlevels,6,j))/2._JPRB))

       If (present(pcape)) then 
         ! Cloud type assignment dependent on CAPE, if available as argument.
         ! Convective clouds (if CAPE larger than 250 J.kg^-1)
         If (pcape(j) > 250._JPRB) then
           If(ksurf(j) == 1)Then
             ! Maritime cumulus
             Where(pcld2(:,j) > 1.0E-10_JPRB) 
               profiles(j) % cloud(5,ntoplevels+1:nlevels+ntoplevels-1) = pcld2(:,j)
               profiles(j) % cfrac(5,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
             End Where
           Else
             ! Continental cumulus
             Where(pcld2(:,j) > 1.0E-10_JPRB)
               profiles(j) % cloud(3,ntoplevels+1:nlevels+ntoplevels-1) = pcld2(:,j)
               profiles(j) % cfrac(3,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
             End Where
           End If
         Else
         ! Stratiform clouds
           If(ksurf(j) == 1)Then
             ! Maritime stratus
             Where(pcld2(:,j) > 1.0E-10_JPRB) 
               profiles(j) % cloud(2,ntoplevels+1:nlevels+ntoplevels-1) = pcld2(:,j)
               profiles(j) % cfrac(2,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
             End Where
           Else
             ! Continental stratus
             Where(pcld2(:,j) > 1.0E-10_JPRB)
               profiles(j) % cloud(1,ntoplevels+1:nlevels+ntoplevels-1) = pcld2(:,j)
               profiles(j) % cfrac(1,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
             End Where
           End If
         End If

       Else

         ! Otherwise assume stratus-type by default.
         If(ksurf(j) == 1)Then
           ! Maritime stratus
           Where(pcld2(:,j) > 1.0E-10_JPRB) 
             profiles(j) % cloud(2,ntoplevels+1:nlevels+ntoplevels-1) = pcld2(:,j)
             profiles(j) % cfrac(2,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
           End Where
         Else
           ! Continental stratus
           Where(pcld2(:,j) > 1.0E-10_JPRB)
             profiles(j) % cloud(1,ntoplevels+1:nlevels+ntoplevels-1) = pcld2(:,j)
             profiles(j) % cfrac(1,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
           End Where
         End If

       End If

       ! Cirrus/ice clouds

       pcld(:,j) = (pav(:,5,j) * ppres(:,j) *100._JPRB * rm)/&
          &       (rgp * pav(:,1,j))*1000._JPRB
       pcld2(:,j) = (pcld(1:nlevels-1,j)+pcld(2:nlevels,j))/2._JPRB

       Where( pcld2(:,j) > 1.0E-10_JPRB )
         profiles(j) % cloud(6,ntoplevels+1:nlevels+ntoplevels-1) = pcld2(:,j)
         profiles(j) % cfrac(6,ntoplevels+1:nlevels+ntoplevels-1) = pclfrac2(:,j)
       End Where
     End If

     ! Other gases

     If( opts % co2_data) Then
       If (ltracer(1)) Then
         profiles(j) % co2 (ntoplevels+1:nlevels+ntoplevels) = pav(:,7,j) * co2_mixratio_to_ppmv
         Where( profiles(j) % co2 (ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*co2min) &
          &     profiles(j) % co2(ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*co2min
       ElseIf( coef_pt % coef % nco2 > 0) Then
         If(.not.linterp) Then
           n = coef_pt % coef % fmv_gas_pos(gas_id_co2)
           profiles(j) % co2  (:) = coef_pt % coef % ref_prfl_mr(:,n)
         Endif
       Endif
     Endif

     If( opts % n2o_data) Then
       profiles(j) % n2o  (ntoplevels+1:nlevels+ntoplevels) = pav(:,8,j) * n2o_mixratio_to_ppmv
       Where( profiles(j) % n2o(ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*n2omin) &
        &     profiles(j) % n2o(ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*n2omin
     Endif

     If( opts % ch4_data) Then
       profiles(j) % ch4  (ntoplevels+1:nlevels+ntoplevels) = pav(:,9,j) * ch4_mixratio_to_ppmv
       Where( profiles(j) % ch4(ntoplevels+1:nlevels+ntoplevels) < 2._JPRB*ch4min) &
        &     profiles(j) % ch4(ntoplevels+1:nlevels+ntoplevels) = 2._JPRB*ch4min
     Endif

     If( opts % co_data) Then
       profiles(j) % co  (ntoplevels+1:nlevels+ntoplevels) = pav(:,10,j) * co_mixratio_to_ppmv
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
     profiles(j) % skin % watertype  = watertype_ocean_water  ! Ignore freshwater for now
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
     profiles(j) % snow_frac      = RMDI               ! Not used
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


  transmission % tau_total       => t__tau_total
  transmission % tau_levels      => t__tau_levels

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

  ! Further preparations
  !-----------------------------------------

  Do j = 1,nchannels
     calcemis(j) = .false.
     If( emissivity(j)  > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity(j)  < .01_JPRB ) calcemis(j) = .true.
     chanprof(j) % chan = channels(j)
     chanprof(j) % prof = lprofiles(j)
  End Do

  call rttov_direct( &
      & errorstatus,     &! out
      & chanprof,        &! in
      & opts,            &! in
      & profiles,        &! in 
      & coef_pt,         &! in
      & calcemis,        &! in
      & emissivity,      &! in
      & emissivity_out,  &! inout
      & transmission,    &! inout
      & radiance,        &! inout 
      & traj )            ! inout

  ! Prepare output
  !--------------------------------------

  emissivity = emissivity_out

  ptbclr  = radiance % bt_clear
  pradclr = radiance % clear

  ptbtot  = radiance % bt
  pradtot = radiance % total

  pradcld = radiance % cloudy

  tausfc = transmission % tau_total
  Do ilev = 1 , nlevels
    tau(ilev,:)        = transmission % tau_levels(ntoplevels+ilev,:)
  End Do
  ! Overcast radiance has become a layer quantity in RTTOV-10
  ! (without change in computations)
  pradcldlev(1,:) = radiance % overcast (1,:)
  Do ilev = 2, nlevels
    pradcldlev(ilev,:) = radiance % overcast (ntoplevels+ilev-1,:)
  End Do

  ! Emissivity / skin temperature retrievals
  ! (done in rttov_ec only)
  !--------------------------------------------

  If ( lretr_emis_tskin .and. errorstatus == 0 ) Then
    Do j = 1,nprofiles
      inearestlev_surf(j:j) = Maxloc(profiles(j) % p, &
       &                        profiles(j) % p < profiles(j) % s2m % p)
      If(inearestlev_surf(j) > nlevels - 1) inearestlev_surf(j) = nlevels - 1
    End Do

    tbcosmic = tcosmic
    Call rttov_calcrad_basic( &
        & chanprof,       &! in
        & coef_pt % coef, &! in
        & tbcosmic,       &! in
        & radcosmic )      ! out

    Call rttov_calcrad_basic( &
        & chanprof,       &! in
        & coef_pt % coef, &! in
        & pobs,           &! in
        & radobs )         ! out

    Do j = 1,nchannels
      iprof = lprofiles(j)
      ee    = emissivity(j)
      trans = tausfc(j)
      rco   = radcosmic(j)
      rts   = radiance % surf(inearestlev_surf(iprof),j)
      rup   = radiance % upclear(j) - ee * trans * rts
      rdn   = radiance % dnclear(j)
      rtb   = radobs(j)

      If (rtb /= RMDI .And. (trans.gt.0.5)) Then 
         ss1=(rtb-((1-ee)*trans*rdn)-rup-((1-ee)*trans*trans*rco))
         ss2=ee*trans
         em1=rtb-rup-rdn*trans-(rco*trans*trans)
         em2=(rts-rdn-(rco*trans))*trans
         If (em2.ne.0) Then
            em=em1/em2
         Else
            em=RMDI
         Endif
         If (ss2.ne.0) Then
            ss=ss1/ss2
         Else
            ss=RMDI
         Endif
       Else
         ss=RMDI
         em=RMDI
       Endif

       radskin(j) = ss 
       pvarout(2,j) = em
       pvarout(3,j) = ee
       pvarout(4,j) = trans
    End Do

    Call rttov_calcbt_basic( &
      & chanprof,       &! in
      & coef_pt % coef, &! in
      & radskin,        &! in
      & pvarout(1,:)  ) ! out
  EndIf

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC
