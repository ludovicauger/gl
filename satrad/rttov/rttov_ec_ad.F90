!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC_AD( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,          &
     & channels, lprofiles,                                       &
     & ppres,   pav,   psav,   pssv, ksurf, emissivity,   pcv,    &
     & ppres_ad,pav_ad,psav_ad,pssv_ad,     emissivity_ad,pcv_ad, &
     & pzenith, pazimuth, psolzenith, psolazimuth, plat, porog,   &
     & lcloud, linterp, ltracer,                                  &
     & ptb, ptb_ad)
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

  Use rttov_types, only : &
    & rttov_coef     ,&
    & rttov_coef_scatt_ir,&
    & rttov_optpar_ir, &
    & profile_type   ,&
    & transmission_type  ,&
    & radiance_type 

  USE MOD_CPARAM, ONLY : &
  ! Imported Scalar Variables with intent (in):
  & njpnsat  ,   &! Total max sats to be used
  & njpnav   ,   &! No. of profile variables
  & njpnsav  ,   &! No. of surface air variables
  & njpnssv  ,   &! No. of skin variables
  & njpncv   ,   &! No. of cloud variables
  & coef     ,   &
  & coef_scatt_ir,&
  & optp     

  Use rttov_ec_temp, only : &
    & temp, temp_ad
! temp and temp_ad are thread private, so we need to add an OpenMP directive prefix,
! in order for xlf_wrap to enable -qsmp=omp
!$

  !
  Use parkind1, Only : jpim     ,jprb
  USE YOMANCS  , ONLY : RMDI

  IMPLICIT NONE

#include "rttov_ad.h"


  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim), INTENT(in)  :: nchannels   ! Number of radiances
  Integer(Kind=jpim) , INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim) , INTENT(in) :: nlevels     ! Number of input levels

  ! Array  arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: lprofiles(nchannels)! Profile indices
  Real(Kind=jprb)    , INTENT(in) :: ppres(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav(nlevels,njpnav+2,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: psav(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: pssv(njpnssv,nprofiles)    ! Surface skin variables
  Real(Kind=jprb) , INTENT(inout) :: ppres_ad(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors
  Real(Kind=jprb) , INTENT(inout) :: pav_ad(nlevels,njpnav+2,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(inout) :: psav_ad(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(inout) :: pssv_ad(njpnssv,nprofiles)    ! Surface skin variables
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(inout) :: pcv_ad(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]


  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation
  LOGICAL, DIMENSION(4) :: ltracer   ! switch for tracers

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: emissivity_ad(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus(nprofiles)  !  return flag 

  Real(Kind=jprb) , INTENT(inout) :: ptb(nchannels)! brightness temperatures (K)
  Real(Kind=jprb) , INTENT(in)    :: ptb_ad(nchannels)! brightness temperatures (K)

! Local variables:

  Type( rttov_coef ), pointer        :: coef_pt          ! coefficients 
  Type(rttov_coef_scatt_ir), pointer :: coef_scatt_ir_pt !
  Type(rttov_optpar_ir), pointer     :: optp_pt          ! 

  Type(profile_type)          :: profiles(nprofiles)
  Type(radiance_type)         :: radiance
  Type(transmission_type)     :: transmission
  Type(profile_type)          :: profiles_ad(nprofiles)
  Type(radiance_type)         :: radiance_ad
  Type(transmission_type)     :: transmission_ad

  Integer(Kind=jpim) :: j,ilev

  Character (len=80) :: errMessage  
  Character (len=11)  :: NameOfRoutine = 'rttov_ec_ad'

  Logical :: calcemis  (nchannels)
  Logical :: addsun  
  Logical :: addaerosl
  Logical :: switchrad  ! true if input is BT


  Real(Kind=jprb), target :: p__p   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__t   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__q   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__o3  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__co2 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__clw (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__co  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__ch4 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__n2o (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__p   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__t   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__q   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__o3  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__co2 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__clw (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__co  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__ch4 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_ad__n2o (nlevels,nprofiles)

  Real(Kind=jprb), target :: p__cloud (ncldtyp, nlevels, nprofiles)
  Real(Kind=jprb), target :: p__cfrac (ncldtyp, nlevels, nprofiles)
  Real(Kind=jprb), target :: p_ad__cloud (ncldtyp, nlevels, nprofiles)
  Real(Kind=jprb), target :: p_ad__cfrac (ncldtyp, nlevels, nprofiles)

  Real(Kind=jprb), target :: t__tau_total        (nchannels)
  Real(Kind=jprb), target :: t__tau_layers       (nlevels, nchannels)
  Real(Kind=jprb), target :: t_ad__tau_total     (nchannels)
  Real(Kind=jprb), target :: t_ad__tau_layers    (nlevels, nchannels)

  Real(Kind=jprb), target :: r__overcast         (nlevels, nchannels)
  Real(Kind=jprb), target :: r__clear            (nchannels)
  Real(Kind=jprb), target :: r__cloudy           (nchannels)
  Real(Kind=jprb), target :: r__total            (nchannels)
  Real(Kind=jprb), target :: r__bt               (nchannels)
  Real(Kind=jprb), target :: r__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r__upclear          (nchannels)
  Real(Kind=jprb), target :: r__dnclear          (nchannels)
  Real(Kind=jprb), target :: r__reflclear        (nchannels)
  Real(Kind=jprb), target :: r__up               (nlevels, nchannels)
  Real(Kind=jprb), target :: r__down             (nlevels, nchannels)
  Real(Kind=jprb), target :: r__surf             (nlevels, nchannels)
  Real(Kind=jprb), target :: r_ad__overcast         (nlevels, nchannels)
  Real(Kind=jprb), target :: r_ad__clear            (nchannels)
  Real(Kind=jprb), target :: r_ad__cloudy           (nchannels)
  Real(Kind=jprb), target :: r_ad__total            (nchannels)
  Real(Kind=jprb), target :: r_ad__bt               (nchannels)
  Real(Kind=jprb), target :: r_ad__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r_ad__upclear          (nchannels)
  Real(Kind=jprb), target :: r_ad__dnclear          (nchannels)
  Real(Kind=jprb), target :: r_ad__reflclear        (nchannels)
  Integer(Kind=jpim) :: n

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_AD',0,ZHOOK_HANDLE)

  errorstatus(:)  = 0

  Nullify(coef_pt)
  Nullify(coef_scatt_ir_pt)
  Nullify(optp_pt)

  ppres_ad(:,:)    = 0.0_JPRB
  pav_ad(:,:,:)    = 0.0_JPRB
  psav_ad(:,:)     = 0.0_JPRB
  pssv_ad(:,:)     = 0.0_JPRB
  pcv_ad(:,:)      = 0.0_JPRB
  emissivity_ad(:) = 0.0_JPRB


  !  The terms "constant" and "variable" are employed here in the sense used 
  !  in variational analysis, i.e. an input variable is a parameter with
  !  respect to which a gradient will be calculated in the associated
  !  tangent linear (TL) and adjoint (AD) routines. 
  !
  !
  !
  coef_pt          => coef(ksat)
  coef_scatt_ir_pt => coef_scatt_ir(ksat)
  optp_pt          => optp(ksat)

  If ( .Not. linterp .And. coef_pt%nlevels /= nlevels ) Then
    errorstatus(:) = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of input levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_AD',1,ZHOOK_HANDLE)

    Return
  End If

  ! allocate model profiles atmospheric arrays with model levels dimension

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

  If ( lcloud ) Then
    Do j = 1, nprofiles
      profiles(j) % cloud    => p__cloud(:,:,j)
      profiles(j) % cfrac    => p__cfrac(:,:,j)
      profiles(j) % cld_data = .True.
      profiles(j) % idg = 4   ! IW -> eff diameter using McFarquar et al (2003)
      profiles(j) % ish = 2   ! Ice crystal shape: Aggregates

      profiles_ad(j) % cloud    => p_ad__cloud(:,:,j)
      profiles_ad(j) % cfrac    => p_ad__cfrac(:,:,j)
      profiles_ad(j) % cld_data = .True.
      profiles_ad(j) % idg = 4! IW -> eff diameter using McFarquar et al (2003)
      profiles_ad(j) % ish = 2! Ice crystal shape: Aggregates
    End Do
  Else
    Do j = 1, nprofiles
      profiles(j) % cld_data    = .False.
      profiles_ad(j) % cld_data = .False.
    End Do
  End If

  If(coef_pt % nco2 > 0) Then
    Do j = 1, nprofiles
       profiles(j) % co2 => p__co2(:,j)
       profiles_ad(j) % co2 => p_ad__co2(:,j)
    End Do
  Endif
  If(coef_pt % nn2o > 0) Then
    Do j = 1, nprofiles
       profiles(j) % n2o => p__n2o(:,j)
       profiles_ad(j) % n2o => p_ad__n2o(:,j)
    End Do
  Endif
  If(coef_pt % nco > 0) Then
    Do j = 1, nprofiles
       profiles(j) % co => p__co(:,j)
       profiles_ad(j) % co => p_ad__co(:,j)
    End Do
  Endif
  If(coef_pt % nch4 > 0) Then
    Do j = 1, nprofiles
       profiles(j) % ch4 => p__ch4(:,j)
       profiles_ad(j) % ch4 => p_ad__ch4(:,j)
    End Do
  Endif


  ! Fill upper air data

  Do j = 1, nprofiles
     profiles(j) % nlevels = nlevels 
     profiles(j) % p    (:) = ppres(:,j)
     profiles(j) % t    (:) = pav(:,1,j)
     profiles(j) % q    (:) = pav(:,2,j) * q_mixratio_to_ppmv
     profiles(j) % o3   (:) = pav(:,3,j) * o3_mixratio_to_ppmv
     Where( profiles(j) % o3 (:) < 2._JPRB*o3min ) &
      &     profiles(j) % o3 (:) = 2._JPRB*o3min
     Where( pav(:,4,j) > clwmin)
       profiles(j) % clw  (:) = pav(:,4,j)
     ElseWhere
       profiles(j) % clw  (:) = clwmin
     End Where

     profiles(j) % ozone_data = .true.
     profiles(j) % clw_data   = profiles(j) % clw(1) > 0.0_JPRB

     If ( lcloud ) Then
       profiles(j) % cloud = 0.0_JPRB
       profiles(j) % cfrac = 0.0_JPRB

       If(ksurf(j) == 1)Then
         ! Maritime stratus
         Where(pav(:,4,j) > 1.0E-10_JPRB)
           profiles(j) % cloud(2,:) = (pav(:,4,j) * profiles(j) % p (:)*100._JPRB * rm)/&
            &       (rgp * profiles(j) % t (:))*1000._JPRB
           profiles(j) % cfrac(2,:) = Max(0._JPRB,Min(1._JPRB,pav(:,6,j)))
         End Where
       Else
         ! Continental stratus
         Where(pav(:,4,j) > 1.0E-10_JPRB)
           profiles(j) % cloud(1,:) = (pav(:,4,j) * profiles(j) % p (:)*100._JPRB * rm)/&
            &       (rgp * profiles(j) % t (:))*1000._JPRB
           profiles(j) % cfrac(1,:) = Max(0._JPRB,Min(1._JPRB,pav(:,6,j)))
         End Where
       End If

       ! Cirrus
       ! As long as RTTOV can't deal with mixed phase in one layer, use ice only where
       ! it is just ice
       Where(pav(:,5,j) > 1.0E-10_JPRB .And. pav(:,4,j) <= 1.0E-10_JPRB)
         profiles(j) % cloud(6,:) = (pav(:,5,j) * profiles(j) % p (:)*100._JPRB * rm) /&
          &       (rgp * profiles(j) % t (:))*1000._JPRB
         profiles(j) % cfrac(6,:) = Max(0._JPRB,Min(1._JPRB,pav(:,6,j)))
       End Where
     End If

     If(coef_pt % nco2 > 0) Then
       If(ltracer(1)) Then
         profiles(j) % co2  (:) = pav(:,7,j) * co2_mixratio_to_ppmv
         Where( profiles(j) % co2(:) < 2._JPRB*co2min) &
          &     profiles(j) % co2  (:) = 2._JPRB*co2min
         profiles(j) % co2_data   = .true.
       Else
         If(linterp) Then
           profiles(j) % co2_data   = .false.
         Else
           n = coef_pt % fmv_gas_pos(gas_id_co2)
           profiles(j) % co2  (:) = coef_pt % ref_prfl_mr(:,n)
           profiles(j) % co2_data   = .true.
         Endif
       Endif
     Else
       profiles(j) % co2_data   = .false.
     Endif

     If(coef_pt % nn2o > 0) Then
       If(ltracer(2)) Then
         profiles(j) % n2o  (:) = pav(:,8,j) * n2o_mixratio_to_ppmv
         Where( profiles(j) % n2o(:) < 2._JPRB*n2omin) &
          &     profiles(j) % n2o  (:) = 2._JPRB*n2omin
         profiles(j) % n2o_data   = .true.
       Else
         If(linterp) Then
           profiles(j) % n2o_data   = .false.
         Else
           n = coef_pt % fmv_gas_pos(gas_id_n2o)
           profiles(j) % n2o  (:) = coef_pt % ref_prfl_mr(:,n)
           profiles(j) % n2o_data   = .true.
         Endif
       Endif
     Else
       profiles(j) % n2o_data   = .false.
     Endif

     If(coef_pt % nch4 > 0) Then
       If(ltracer(3)) Then
         profiles(j) % ch4  (:) = pav(:,9,j) * ch4_mixratio_to_ppmv
         Where( profiles(j) % ch4(:) < 2._JPRB*ch4min) &
          &     profiles(j) % ch4  (:) = 2._JPRB*ch4min
         profiles(j) % ch4_data   = .true.
       Else
         If(linterp) Then
           profiles(j) % ch4_data   = .false.
         Else
           n = coef_pt % fmv_gas_pos(gas_id_ch4)
           profiles(j) % ch4  (:) = coef_pt % ref_prfl_mr(:,n)
           profiles(j) % ch4_data   = .true.
         Endif
       Endif
     Else
       profiles(j) % ch4_data   = .false.
     Endif

     If(coef_pt % nco > 0) Then
       If(ltracer(4)) Then
         profiles(j) % co  (:) = pav(:,10,j) * co_mixratio_to_ppmv
         Where( profiles(j) % co(:) < 2._JPRB*comin) &
          &     profiles(j) % co  (:) = 2._JPRB*comin
         profiles(j) % co_data   = .true.
       Else
         If(linterp) Then
           profiles(j) % co_data   = .false.
         Else
           n = coef_pt % fmv_gas_pos(gas_id_co)
           profiles(j) % co  (:) = coef_pt % ref_prfl_mr(:,n)
           profiles(j) % co_data   = .true.
         Endif
       Endif
     Else
       profiles(j) % co_data   = .false.
     Endif

     ! Fill surface data

     profiles(j) % s2m % t = psav(1,j)
     profiles(j) % s2m % q = psav(2,j) * q_mixratio_to_ppmv
     profiles(j) % s2m % p = psav(3,j)
     profiles(j) % s2m % u = psav(4,j)
     profiles(j) % s2m % v = psav(5,j)
     profiles(j) % s2m % o = pav(nlevels,3,j) * o3_mixratio_to_ppmv ! doesn't seem to be used 
     profiles(j) % s2m % wfetc = 100.0_JPRB ! used for solar computations only

     profiles(j) % skin % t = pssv(1,j)
     profiles(j) % skin % fastem(1)  = 0.0_JPRB
     profiles(j) % skin % fastem(2)  = 0.0_JPRB
     profiles(j) % skin % fastem(3)  = 0.0_JPRB
     profiles(j) % skin % fastem(4)  = 0.0_JPRB
     profiles(j) % skin % fastem(5)  = 0.0_JPRB
     profiles(j) % skin % surftype   = ksurf(j)
     profiles(j) % skin % watertype  = watertype_ocean_water ! doesn't get used

     ! Fill cloud and other data

     profiles(j) % ctp            = pcv(1,j)
     profiles(j) % cfraction      = pcv(2,j)

     profiles(j) % zenangle       = pzenith(j)
     profiles(j) % azangle        = pazimuth(j)
     profiles(j) % sunzenangle    = psolzenith(j)
     profiles(j) % sunazangle     = psolazimuth(j)

     profiles(j) % latitude       = plat(j)
     profiles(j) % elevation      = porog(j)/1000.0_JPRB   ! km

     profiles(j) % addsolar  = .False.
     profiles(j) % addrefrac = .False.  ! Could set to true, but effect small
     profiles(j) % aer_data = .False.
     profiles(j) % addwatrcl = .False.

     ! AD...

     profiles_ad(j) % nlevels = nlevels 
     profiles_ad(j) % p    (:) = 0.0_JPRB
     profiles_ad(j) % t    (:) = 0.0_JPRB
     profiles_ad(j) % q    (:) = 0.0_JPRB
     profiles_ad(j) % o3   (:) = 0.0_JPRB
     profiles_ad(j) % clw  (:) = 0.0_JPRB

     profiles_ad(j) % ozone_data = .true.
     profiles_ad(j) % clw_data   = profiles(j) % clw_data

     If ( lcloud ) Then
       profiles_ad(j) % cloud = 0.0_JPRB
       profiles_ad(j) % cfrac = 0.0_JPRB
     Endif

     If(coef_pt % nco2 > 0) Then
       profiles_ad(j) % co2  (:) = 0.0_JPRB
       profiles_ad(j) % co2_data   = .true.
     Else
       profiles_ad(j) % co2_data   = .false.
     Endif

     If(coef_pt % nn2o > 0) Then
       profiles_ad(j) % n2o  (:) = 0.0_JPRB
       profiles_ad(j) % n2o_data   = .true.
     Else
       profiles_ad(j) % n2o_data   = .false.
     Endif

     If(coef_pt % nch4 > 0) Then
       profiles_ad(j) % ch4  (:) = 0.0_JPRB
       profiles_ad(j) % ch4_data   = .true.
     Else
       profiles_ad(j) % ch4_data   = .false.
     Endif

     If(coef_pt % nco > 0) Then
       profiles_ad(j) % co  (:) = 0.0_JPRB
       profiles_ad(j) % co_data   = .true.
     Else
       profiles_ad(j) % co_data   = .false.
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
     profiles_ad(j) % skin % watertype  = watertype_ocean_water ! doesn't get used

     ! Fill cloud and other data

     profiles_ad(j) % ctp            = 0.0_JPRB
     profiles_ad(j) % cfraction      = 0.0_JPRB

     profiles_ad(j) % zenangle       = 0.0_JPRB
     profiles_ad(j) % azangle        = 0.0_JPRB
     profiles_ad(j) % sunzenangle    = 0.0_JPRB
     profiles_ad(j) % sunazangle     = 0.0_JPRB

     profiles_ad(j) % latitude       = 0.0_JPRB
     profiles_ad(j) % elevation      = 0.0_JPRB   ! km

     profiles_ad(j) % addsolar  = .False.
     profiles_ad(j) % addrefrac = .False.  ! Could set to true I think
     profiles_ad(j) % aer_data = .False.
     profiles_ad(j) % addwatrcl = .False.

  End Do

  transmission % tau_total       => t__tau_total   ! These are used in direct
  transmission % tau_layers      => t__tau_layers  ! model only
  transmission_ad % tau_total    => t_ad__tau_total   
  transmission_ad % tau_layers   => t_ad__tau_layers  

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

  Do j = 1,nchannels
     calcemis(j) = .false.
     If( emissivity(j)  > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity(j)  < .01_JPRB ) calcemis(j) = .true.
  End Do

  radiance_ad % clear    = 0.0_JPRB
  radiance_ad % cloudy   = 0.0_JPRB
  radiance_ad % total    = 0.0_JPRB
! If (lcloud) Then
    radiance_ad % bt       = ptb_ad     ! Others ignored 
    radiance_ad % bt_clear = 0.0_JPRB   ! by RTTOV
! Else
!   radiance_ad % bt       = 0.0_JPRB   ! Others ignored
!   radiance_ad % bt_clear = ptb_ad     ! by RTTOV
! End If
  radiance_ad % upclear  = 0.0_JPRB
  radiance_ad % dnclear  = 0.0_JPRB
  radiance_ad % reflclear= 0.0_JPRB
  radiance_ad % overcast = 0.0_JPRB

  transmission_ad % tau_total  = 0.0_JPRB
  transmission_ad % tau_layers = 0.0_JPRB

  addsun    = .False.
  addaerosl = .False.
  switchrad = .True.
  call rttov_ad( &
      & errorstatus,     &! out
      & nprofiles,       &! in
      & nchannels,       &! in
      & channels,        &! in
      & lprofiles,       &! in
      & linterp,         &! in
      & profiles,        &! in 
      & profiles_ad,     &! inout 
      & coef_pt,         &! in
      & coef_scatt_ir_pt,&! in
      & optp_pt,         &! in
      & addsun,          &! in
      & addaerosl,       &! in
      & lcloud,          &! in
      & switchrad,       &! in
      & calcemis,        &! in
      & emissivity,      &! inout 
      & emissivity_ad,   &! inout
      & transmission,    &! inout
      & transmission_ad, &! inout
      & radiance,        &! inout 
      & radiance_ad,     &! inout 
      & temp,            &! inout 
      & temp_ad )         ! inout

  ptb = radiance % bt

  Do j = 1, nprofiles

     ! AD: Fill upper air data

     If ( lcloud ) Then

       If(ksurf(j) == 1)Then
         ! Maritime stratus
         Where(pav(:,4,j) > 1.0E-10_JPRB)
           Where(pav(:,6,j) <= 1._JPRB .AND. pav(:,6,j) >= 0._JPRB )
             pav_ad(:,6,j) = pav_ad(:,6,j) + profiles_ad(j) % cfrac(2,:)
           End Where
           pav_ad(:,4,j) = pav_ad(:,4,j) + profiles_ad(j) % cloud(2,:) * &
            &  100000._JPRB * rm/rgp * profiles(j) % p (:)/profiles(j) % t (:)
           profiles_ad(j) % p (:) = profiles_ad(j) % p (:) + &
            &  profiles_ad(j) % cloud(2,:) * 100000._JPRB * rm/rgp * &
            &  pav(:,4,j)/profiles(j) % t (:)
           profiles_ad(j) % t (:) = profiles_ad(j) % t (:) + &
            &  profiles_ad(j) % cloud(2,:) * 100000._JPRB * rm/rgp * &
            &  pav(:,4,j) * profiles(j) % p (:)/profiles(j) % t (:)**2
         End Where
       Else
         ! Continental stratus
         Where(pav(:,4,j) > 1.0E-10_JPRB)
           Where(pav(:,6,j) <= 1._JPRB .AND. pav(:,6,j) >= 0._JPRB )
             pav_ad(:,6,j) = pav_ad(:,6,j) + profiles_ad(j) % cfrac(1,:)
           End Where
           pav_ad(:,4,j) = pav_ad(:,4,j) + profiles_ad(j) % cloud(1,:) * &
            &  100000._JPRB * rm/rgp * profiles(j) % p (:)/profiles(j) % t (:)
           profiles_ad(j) % p (:) = profiles_ad(j) % p (:) + &
            &  profiles_ad(j) % cloud(1,:) * 100000._JPRB * rm/rgp * &
            &  pav(:,4,j)/profiles(j) % t (:)
           profiles_ad(j) % t (:) = profiles_ad(j) % t (:) + &
            &  profiles_ad(j) % cloud(1,:) * 100000._JPRB * rm/rgp * &
            &  pav(:,4,j) * profiles(j) % p (:)/profiles(j) % t (:)**2
         End Where
       End If

       ! Cirrus
       ! As long as RTTOV can't deal with mixed phase in one layer, use ice only where
       ! it is just ice
       Where(pav(:,5,j) > 1.0E-10_JPRB .And. pav(:,4,j) <= 1.0E-10_JPRB)
         Where(pav(:,6,j) <= 1._JPRB .AND. pav(:,6,j) >= 0._JPRB )
           pav_ad(:,6,j) = pav_ad(:,6,j) + profiles_ad(j) % cfrac(6,:)
         End Where
         pav_ad(:,5,j) = pav_ad(:,5,j) + profiles_ad(j) % cloud(6,:) * &
          &  100000._JPRB * rm/rgp * profiles(j) % p (:)/profiles(j) % t (:)
         profiles_ad(j) % p (:) = profiles_ad(j) % p (:) + &
          &  profiles_ad(j) % cloud(6,:) * 100000._JPRB * rm/rgp * &
          &  pav(:,5,j)/profiles(j) % t (:)
         profiles_ad(j) % t (:) = profiles_ad(j) % t (:) + &
          &  profiles_ad(j) % cloud(6,:) * 100000._JPRB * rm/rgp * &
          &  pav(:,5,j) * profiles(j) % p (:)/profiles(j) % t (:)**2
       End Where
     End If

     ppres_ad(:,j) = ppres_ad(:,j) + profiles_ad(j) % p
     pav_ad(:,1,j) = pav_ad(:,1,j) + profiles_ad(j) % t
     pav_ad(:,2,j) = pav_ad(:,2,j) + profiles_ad(j) % q  * q_mixratio_to_ppmv
     Where( pav(:,3,j) * o3_mixratio_to_ppmv >= 2._JPRB*o3min)
       pav_ad(:,3,j) = pav_ad(:,3,j) + profiles_ad(j) % o3 * o3_mixratio_to_ppmv
     End Where
     Where( pav(:,4,j) > clwmin)
       pav_ad(:,4,j) = pav_ad(:,4,j) + profiles_ad(j) % clw 
     End Where

     If(coef_pt % nco2 > 0) Then
       If(ltracer(1)) Then
         Where( pav(:,7,j) * co2_mixratio_to_ppmv > 2._JPRB*co2min )
           pav_ad(:,7,j) = pav_ad(:,7,j) &
            &  + profiles_ad(j) % co2 * co2_mixratio_to_ppmv
         End Where
       Else
         If(linterp) Then
           ! Do nothing
         Else
           ! Do nothing
         Endif
       Endif
     Else
       ! Do nothing
     Endif

     If(coef_pt % nn2o > 0) Then
       If(ltracer(2)) Then
         Where( pav(:,8,j) * n2o_mixratio_to_ppmv > 2._JPRB*n2omin )
           pav_ad(:,8,j) = pav_ad(:,8,j) &
            &  + profiles_ad(j) % n2o * n2o_mixratio_to_ppmv
         End Where
       Else
         If(linterp) Then
           ! Do nothing
         Else
           ! Do nothing
         Endif
       Endif
     Else
       ! Do nothing
     Endif

     If(coef_pt % nch4 > 0) Then
       If(ltracer(3)) Then
         Where( pav(:,9,j) * ch4_mixratio_to_ppmv > 2._JPRB*ch4min )
           pav_ad(:,9,j) = pav_ad(:,9,j) &
            &  + profiles_ad(j) % ch4 * ch4_mixratio_to_ppmv
         End Where
       Else
         If(linterp) Then
           ! Do nothing
         Else
           ! Do nothing
         Endif
       Endif
     Else
       ! Do nothing
     Endif

     If(coef_pt % nco > 0) Then
       If(ltracer(4)) Then
         Where( pav(:,10,j) * co_mixratio_to_ppmv > 2._JPRB*comin )
           pav_ad(:,10,j) = pav_ad(:,10,j) &
            &  + profiles_ad(j) % co * co_mixratio_to_ppmv
         End Where
       Else
         If(linterp) Then
           ! Do nothing
         Else
           ! Do nothing
         Endif
       Endif
     Else
       ! Do nothing
     Endif



     ! Fill surface data

     psav_ad(1,j) = psav_ad(1,j) + profiles_ad(j) % s2m % t  
     psav_ad(2,j) = psav_ad(2,j) &
      &  + profiles_ad(j) % s2m % q * q_mixratio_to_ppmv
     psav_ad(3,j) = psav_ad(3,j) + profiles_ad(j) % s2m % p 
     psav_ad(4,j) = psav_ad(4,j) + profiles_ad(j) % s2m % u 
     psav_ad(5,j) = psav_ad(5,j) + profiles_ad(j) % s2m % v 
     pav_ad(nlevels,3,j) = pav_ad(nlevels,3,j) &
      &  + profiles_ad(j) % s2m % o * o3_mixratio_to_ppmv 

     pssv_ad(1,j) = pssv_ad(1,j) + profiles_ad(j) % skin % t  

     ! Fill cloud and other data

     pcv_ad(1,j) = pcv_ad(1,j) + profiles_ad(j) % ctp 
     pcv_ad(2,j) = pcv_ad(2,j) + profiles_ad(j) % cfraction 

  End Do

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_AD',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_AD
