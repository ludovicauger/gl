!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC_K( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,       &
     & channels, lprofiles,                                    &
     & ppres,pav,   psav,   pssv, ksurf, emissivity,   pcv,    &
     &       pav_k, psav_k, pssv_k,      emissivity_k, pcv_k,  &
     & pzenith, pazimuth, psolzenith, psolazimuth, plat, porog,&
     & lcloud,                                                 &
     & ptbclr, ptb_k)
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
!        18/11/2003  Interface to RTTOV8 rttov_k (D.Salmond)
!  1.0   04/12/2003  Optimisation (J Hague and D Salmond ECMWF)
!        10/05/2004  Update interface to RTTOV8 rttov_k (D.Salmond)
!        17/05/2006  Fix bug in polarisation indexing (N Bormann)
!        09/08/2007  Revamp for RTTOV-9 - note: this has never been tested 
!                    (N. Bormann)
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
    & temp, temp_k
! temp and temp_k are thread private, so we need to add an OpenMP directive prefix,
! in order for xlf_wrap to enable -qsmp=omp
!$

  !
  Use parkind1, Only : jpim     ,jprb
  USE YOMANCS  , ONLY : RMDI

  IMPLICIT NONE

#include "rttov_k.h"


  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: ksat        ! Satellite index (see rttvi)
  Integer(Kind=jpim), INTENT(in)  :: nchannels   ! Number of radiances
  Integer(Kind=jpim) , INTENT(in) :: nprofiles   ! Number of profiles
  Integer(Kind=jpim) , INTENT(in) :: nlevels     ! Number of input levels

  ! Array  arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: channels(nchannels) ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: lprofiles(nchannels)! Profile indices
  Real(Kind=jprb)    , INTENT(in) :: ppres(nlevels)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav(nlevels,njpnav,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: psav(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: pssv(njpnssv,nprofiles)    ! Surface skin variables
  Real(Kind=jprb) , INTENT(inout) :: pav_k(nlevels,njpnav,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(inout) :: psav_k(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(inout) :: pssv_k(njpnssv,nprofiles)    ! Surface skin variables
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(inout) :: pcv_k(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]


  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: emissivity_k(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus(nprofiles)  !  return flag 

  Real(Kind=jprb) , INTENT(out)   :: ptbclr(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(inout)   :: ptb_k(nchannels)! clear brightness temperatures (K)

! Local variables:

  Type( rttov_coef ), pointer        :: coef_pt          ! coefficients 
  Type(rttov_coef_scatt_ir), pointer :: coef_scatt_ir_pt !
  Type(rttov_optpar_ir), pointer     :: optp_pt          ! 

  Type(profile_type)          :: profiles(nprofiles)
  Type(radiance_type)         :: radiance
  Type(transmission_type)     :: transmission
  Type(profile_type)          :: profiles_k(nprofiles)
  Type(radiance_type)         :: radiance_k
  Type(transmission_type)     :: transmission_k

  Integer(Kind=jpim) :: j,ilev

  Character (len=80) :: errMessage  
  Character (len=10)  :: NameOfRoutine = 'rttov_ec_k'

  Logical :: calcemis  (nchannels)
  Logical :: addinterp 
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
  Real(Kind=jprb), target :: p_k__p   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_k__t   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_k__q   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_k__o3  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_k__co2 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_k__clw (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_k__co  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_k__ch4 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_k__n2o (nlevels,nprofiles)

  Real(Kind=jprb), target :: p__cloud (ncldtyp, nlevels, nprofiles)
  Real(Kind=jprb), target :: p__cfrac (ncldtyp, nlevels, nprofiles)
  Real(Kind=jprb), target :: p_k__cloud (ncldtyp, nlevels, nprofiles)
  Real(Kind=jprb), target :: p_k__cfrac (ncldtyp, nlevels, nprofiles)

  Real(Kind=jprb), target :: t__tau_total        (nchannels)
  Real(Kind=jprb), target :: t__tau_layers       (nlevels, nchannels)
  Real(Kind=jprb), target :: t_k__tau_total     (nchannels)
  Real(Kind=jprb), target :: t_k__tau_layers    (nlevels, nchannels)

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

  Real(Kind=jprb), target :: r_k__overcast         (nlevels, nchannels)
  Real(Kind=jprb), target :: r_k__clear            (nchannels)
  Real(Kind=jprb), target :: r_k__cloudy           (nchannels)
  Real(Kind=jprb), target :: r_k__total            (nchannels)
  Real(Kind=jprb), target :: r_k__bt               (nchannels)
  Real(Kind=jprb), target :: r_k__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r_k__upclear          (nchannels)
  Real(Kind=jprb), target :: r_k__dnclear          (nchannels)
  Real(Kind=jprb), target :: r_k__reflclear        (nchannels)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_K',0,ZHOOK_HANDLE)

  errorstatus(:)  = 0

  pav_k(:,:,:)    = 0.0_JPRB
  psav_k(:,:)     = 0.0_JPRB
  pssv_k(:,:)     = 0.0_JPRB
  pcv_k(:,:)      = 0.0_JPRB
  emissivity_k(:) = 0.0_JPRB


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

  If (coef_pt%nlevels /= nlevels) Then
    errorstatus(:) = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_K',1,ZHOOK_HANDLE)

    Return
  End If

  ! allocate model profiles atmospheric arrays with model levels dimension

  Do j = 1, nprofiles
     profiles(j) % p   => p__p  (:,j)
     profiles(j) % t   => p__t  (:,j)
     profiles(j) % q   => p__q  (:,j)
     profiles(j) % o3  => p__o3 (:,j)
     profiles(j) % clw => p__clw(:,j)
     profiles_k(j) % p   => p_k__p  (:,j)
     profiles_k(j) % t   => p_k__t  (:,j)
     profiles_k(j) % q   => p_k__q  (:,j)
     profiles_k(j) % o3  => p_k__o3 (:,j)
     profiles_k(j) % clw => p_k__clw(:,j)
  End Do

  If ( lcloud ) Then
    Do j = 1, nprofiles
      profiles(j) % cloud    => p__cloud(:,:,j)
      profiles(j) % cfrac    => p__cfrac(:,:,j)
      profiles(j) % cld_data = .True.
      profiles(j) % idg = 4   ! IW -> eff diameter using McFarquar et al (2003)
      profiles(j) % ish = 2   ! Ice crystal shape: Aggregates

      profiles_k(j) % cloud    => p_k__cloud(:,:,j)
      profiles_k(j) % cfrac    => p_k__cfrac(:,:,j)
      profiles_k(j) % cld_data = .True.
      profiles_k(j) % idg = 4! IW -> eff diameter using McFarquar et al (2003)
      profiles_k(j) % ish = 2! Ice crystal shape: Aggregates
    End Do
  Else
    Do j = 1, nprofiles
      profiles(j) % cld_data    = .False.
      profiles_k(j) % cld_data = .False.
    End Do
  End If

  If(coef_pt % nco2 > 0) Then
    Do j = 1, nprofiles
       profiles(j) % co2 => p__co2(:,j)
       profiles_k(j) % co2 => p_k__co2(:,j)
    End Do
  Endif
  If(coef_pt % nn2o > 0) Then
    Do j = 1, nprofiles
       profiles(j) % n2o => p__n2o(:,j)
       profiles_k(j) % n2o => p_k__n2o(:,j)
    End Do
  Endif
  If(coef_pt % nco > 0) Then
    Do j = 1, nprofiles
       profiles(j) % co => p__co(:,j)
       profiles_k(j) % co => p_k__co(:,j)
    End Do
  Endif
  If(coef_pt % nch4 > 0) Then
    Do j = 1, nprofiles
       profiles(j) % ch4 => p__ch4(:,j)
       profiles_k(j) % ch4 => p_k__ch4(:,j)
    End Do
  Endif


  ! Fill upper air data

  Do j = 1, nprofiles
     profiles(j) % nlevels = nlevels 
     profiles(j) % p    (:) = ppres(:)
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
       If(njpnav < 5) Then
         profiles(j) % co2  (:) = 377.0_JPRB
       Else
         profiles(j) % co2  (:) = pav(:,7,j) * co2_mixratio_to_ppmv
         Where( profiles(j) % co2(:) < 2._JPRB*co2min) &
          &     profiles(j) % co2(:) = 2._JPRB*co2min
       Endif
       profiles(j) % co2_data   = .true.
     Else
       profiles(j) % co2_data   = .false.
     Endif

     If(coef_pt % nn2o > 0) Then
       If(njpnav < 6) Then
         errorstatus(:) = errorstatus_fatal
         Write( errMessage, &
          & '( "Coef file needs N2O for ",i4,i4,i4)' ) &
          & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
         Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_K',1,ZHOOK_HANDLE)

         Return
       Else
         profiles(j) % n2o  (:) = pav(:,8,j) * n2o_mixratio_to_ppmv
         Where( profiles(j) % n2o(:) < 2._JPRB*n2omin) &
          &     profiles(j) % n2o(:) = 2._JPRB*n2omin
       Endif
       profiles(j) % n2o_data   = .true.
     Else
       profiles(j) % n2o_data   = .false.
     Endif

     If(coef_pt % nch4 > 0) Then
       If(njpnav < 7) Then
         errorstatus(:) = errorstatus_fatal
         Write( errMessage, &
          & '( "Coef file needs CH4 for ",i4,i4,i4)' ) &
          & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
         Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_K',1,ZHOOK_HANDLE)

         Return
       Else
         profiles(j) % ch4  (:) = pav(:,9,j) * ch4_mixratio_to_ppmv
         Where( profiles(j) % ch4(:) < 2._JPRB*ch4min) &
          &     profiles(j) % ch4(:) = 2._JPRB*ch4min
       Endif
       profiles(j) % ch4_data   = .true.
     Else
       profiles(j) % ch4_data   = .false.
     Endif

     If(coef_pt % nco > 0) Then
       If(njpnav < 8) Then
         errorstatus(:) = errorstatus_fatal
         Write( errMessage, &
          & '( "Coef file needs CO for ",i4,i4,i4)' ) &
          & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
         Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_K',1,ZHOOK_HANDLE)

         Return
       Else
         profiles(j) % co  (:) = pav(:,10,j) * co_mixratio_to_ppmv
         Where( profiles(j) % co(:) < 2._JPRB*comin) &
          &     profiles(j) % co(:) = 2._JPRB*comin
       Endif
       profiles(j) % co_data   = .true.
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


     profiles_k(j) % nlevels = nlevels 
     profiles_k(j) % p    (:) = 0.0_JPRB
     profiles_k(j) % t    (:) = 0.0_JPRB
     profiles_k(j) % q    (:) = 0.0_JPRB
     profiles_k(j) % o3   (:) = 0.0_JPRB
     profiles_k(j) % clw  (:) = 0.0_JPRB

     profiles_k(j) % ozone_data = .true.
     profiles_k(j) % clw_data   = profiles(j) % clw(1) > 0.0_JPRB

     If ( lcloud ) Then
       profiles_k(j) % cloud = 0.0_JPRB
       profiles_k(j) % cfrac = 0.0_JPRB
     Endif

     If(coef_pt % nco2 > 0) Then
       profiles_k(j) % co2  (:) = 0.0_JPRB
       profiles_k(j) % co2_data   = .true.
     Else
       profiles_k(j) % co2_data   = .false.
     Endif

     If(coef_pt % nn2o > 0) Then
       profiles_k(j) % n2o  (:) = 0.0_JPRB
       profiles_k(j) % n2o_data   = .true.
     Else
       profiles_k(j) % n2o_data   = .false.
     Endif

     If(coef_pt % nch4 > 0) Then
       profiles_k(j) % ch4  (:) = 0.0_JPRB
       profiles_k(j) % ch4_data   = .true.
     Else
       profiles_k(j) % ch4_data   = .false.
     Endif

     If(coef_pt % nco > 0) Then
       profiles_k(j) % co  (:) = 0.0_JPRB
       profiles_k(j) % co_data   = .true.
     Else
       profiles_k(j) % co_data   = .false.
     Endif

     ! Fill surface data

     profiles_k(j) % s2m % t = 0.0_JPRB
     profiles_k(j) % s2m % q = 0.0_JPRB
     profiles_k(j) % s2m % p = 0.0_JPRB
     profiles_k(j) % s2m % u = 0.0_JPRB
     profiles_k(j) % s2m % v = 0.0_JPRB
     profiles_k(j) % s2m % o = 0.0_JPRB
     profiles_k(j) % s2m % wfetc = 0.0_JPRB

     profiles_k(j) % skin % t = 0.0_JPRB
     profiles_k(j) % skin % fastem(1)  = 0.0_JPRB
     profiles_k(j) % skin % fastem(2)  = 0.0_JPRB
     profiles_k(j) % skin % fastem(3)  = 0.0_JPRB
     profiles_k(j) % skin % fastem(4)  = 0.0_JPRB
     profiles_k(j) % skin % fastem(5)  = 0.0_JPRB
     profiles_k(j) % skin % surftype   = ksurf(j)
     profiles_k(j) % skin % watertype  = watertype_ocean_water ! doesn't get used

     ! Fill cloud and other data

     profiles_k(j) % ctp            = 0.0_JPRB
     profiles_k(j) % cfraction      = 0.0_JPRB

     profiles_k(j) % zenangle       = 0.0_JPRB
     profiles_k(j) % azangle        = 0.0_JPRB
     profiles_k(j) % sunzenangle    = 0.0_JPRB
     profiles_k(j) % sunazangle     = 0.0_JPRB

     profiles_k(j) % latitude       = 0.0_JPRB
     profiles_k(j) % elevation      = 0.0_JPRB   ! km

     profiles_k(j) % addsolar  = .False.
     profiles_k(j) % addrefrac = .False.  ! Could set to true I think
     profiles_k(j) % aer_data = .False.
     profiles_k(j) % addwatrcl = .False.

  End Do

  transmission % tau_total       => t__tau_total   ! These are used in direct
  transmission % tau_layers      => t__tau_layers  ! model only
  transmission_k % tau_total     => t_k__tau_total   
  transmission_k % tau_layers    => t_k__tau_layers  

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
  radiance_k % clear     => r_k__clear
  radiance_k % cloudy    => r_k__cloudy
  radiance_k % total     => r_k__total
  radiance_k % bt        => r_k__bt
  radiance_k % bt_clear  => r_k__bt_clear
  radiance_k % upclear   => r_k__upclear
  radiance_k % dnclear   => r_k__dnclear
  radiance_k % reflclear => r_k__reflclear
  radiance_k % overcast  => r_k__overcast

  Do j = 1,nchannels
     calcemis(j) = .false.
     If( emissivity(j)  > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity(j)  < .01_JPRB ) calcemis(j) = .true.
  End Do

  radiance_k % clear    = 0.0_JPRB
  radiance_k % cloudy   = 0.0_JPRB
  radiance_k % total    = 0.0_JPRB
  If (lcloud) Then
    radiance_k % bt       = ptb_k     ! Others ignored 
    radiance_k % bt_clear = 0.0_JPRB   ! by RTTOV
  Else
    radiance_k % bt       = 0.0_JPRB   ! Others ignored
    radiance_k % bt_clear = ptb_k     ! by RTTOV
  End If
  radiance_k % upclear  = 0.0_JPRB
  radiance_k % dnclear  = 0.0_JPRB
  radiance_k % reflclear= 0.0_JPRB
  radiance_k % overcast = 0.0_JPRB

  transmission_k % tau_total  = 0.0_JPRB
  transmission_k % tau_layers = 0.0_JPRB

  addinterp = .False.   ! .true. won't work yet
  addsun    = .False.
  addaerosl = .False.
  switchrad = .True.
  call rttov_k( &
      & errorstatus,     &! out
      & nprofiles,       &! in
      & nchannels,       &! in
      & channels,        &! in
      & lprofiles,       &! in
      & addinterp,       &! in
      & profiles,        &! in 
      & profiles_k,      &! inout 
      & coef_pt,         &! in
      & coef_scatt_ir_pt,&! in
      & optp_pt,         &! in
      & addsun,          &! in
      & addaerosl,       &! in
      & lcloud,          &! in
      & switchrad,       &! in
      & calcemis,        &! in
      & emissivity,      &! inout 
      & emissivity_k,    &! inout
      & transmission,    &! inout
      & transmission_k,  &! inout
      & radiance,        &! inout 
      & radiance_k,      &! inout 
      & temp,            &! inout 
      & temp_k )          ! inout

  ptbclr = radiance % bt_clear

  Do j = 1, nprofiles

     If ( lcloud ) Then

       If(ksurf(j) == 1)Then
         ! Maritime stratus
         Where(pav(:,4,j) > 1.0E-10_JPRB)
           Where(pav(:,6,j) <= 1._JPRB .AND. pav(:,6,j) >= 0._JPRB )
             pav_k(:,6,j) = pav_k(:,6,j) + profiles_k(j) % cfrac(2,:)
           End Where
           pav_k(:,4,j) = pav_k(:,4,j) + profiles_k(j) % cloud(2,:) * &
            &  100000._JPRB * rm/rgp * profiles(j) % p (:)/profiles(j) % t (:)
           profiles_k(j) % p (:) = profiles_k(j) % p (:) + &
            &  profiles_k(j) % cloud(2,:) * 100000._JPRB * rm/rgp * &
            &  pav(:,4,j)/profiles(j) % t (:)
           profiles_k(j) % t (:) = profiles_k(j) % t (:) + &
            &  profiles_k(j) % cloud(2,:) * 100000._JPRB * rm/rgp * &
            &  pav(:,4,j) * profiles(j) % p (:)/profiles(j) % t (:)**2
         End Where
       Else
         ! Continental stratus
         Where(pav(:,4,j) > 1.0E-10_JPRB)
           Where(pav(:,6,j) <= 1._JPRB .AND. pav(:,6,j) >= 0._JPRB )
             pav_k(:,6,j) = pav_k(:,6,j) + profiles_k(j) % cfrac(1,:)
           End Where
           pav_k(:,4,j) = pav_k(:,4,j) + profiles_k(j) % cloud(1,:) * &
            &  100000._JPRB * rm/rgp * profiles(j) % p (:)/profiles(j) % t (:)
           profiles_k(j) % p (:) = profiles_k(j) % p (:) + &
            &  profiles_k(j) % cloud(1,:) * 100000._JPRB * rm/rgp * &
            &  pav(:,4,j)/profiles(j) % t (:)
           profiles_k(j) % t (:) = profiles_k(j) % t (:) + &
            &  profiles_k(j) % cloud(1,:) * 100000._JPRB * rm/rgp * &
            &  pav(:,4,j) * profiles(j) % p (:)/profiles(j) % t (:)**2
         End Where
       End If

       ! Cirrus
       ! As long as RTTOV can't deal with mixed phase in one layer, use ice only where
       ! it is just ice
       Where(pav(:,5,j) > 1.0E-10_JPRB .And. pav(:,4,j) <= 1.0E-10_JPRB)
         Where(pav(:,6,j) <= 1._JPRB .AND. pav(:,6,j) >= 0._JPRB )
           pav_k(:,6,j) = pav_k(:,6,j) + profiles_k(j) % cfrac(6,:)
         End Where
         pav_k(:,5,j) = pav_k(:,5,j) + profiles_k(j) % cloud(6,:) * &
          &  100000._JPRB * rm/rgp * profiles(j) % p (:)/profiles(j) % t (:)
         profiles_k(j) % p (:) = profiles_k(j) % p (:) + &
          &  profiles_k(j) % cloud(6,:) * 100000._JPRB * rm/rgp * &
          &  pav(:,5,j)/profiles(j) % t (:)
         profiles_k(j) % t (:) = profiles_k(j) % t (:) + &
          &  profiles_k(j) % cloud(6,:) * 100000._JPRB * rm/rgp * &
          &  pav(:,5,j) * profiles(j) % p (:)/profiles(j) % t (:)**2
       End Where
     End If

     ! K: Fill upper air data

     pav_k(:,1,j) = profiles_k(j) % t
     pav_k(:,2,j) = profiles_k(j) % q  * q_mixratio_to_ppmv
     Where( pav(:,3,j) * o3_mixratio_to_ppmv >= 2._JPRB*o3min)
       pav_k(:,3,j) = profiles_k(j) % o3 * o3_mixratio_to_ppmv
     End Where
     Where( pav(:,4,j) > clwmin)
       pav_k(:,4,j) = profiles_k(j) % clw 
     End Where

     If(coef_pt % nco2 > 0) Then
       If(njpnav < 5) Then
       ! Do nothing
       Else
         Where( pav(:,7,j) * co2_mixratio_to_ppmv > 2._JPRB*co2min )
           pav_k(:,7,j) = profiles_k(j) % co2 * co2_mixratio_to_ppmv
         End Where
       Endif
     Endif

     If(coef_pt % nn2o > 0) Then
       If(njpnav < 6) Then
       ! Do nothing
       Else
         Where( pav(:,8,j) * n2o_mixratio_to_ppmv > 2._JPRB*n2omin )
           pav_k(:,8,j) = profiles_k(j) % n2o * n2o_mixratio_to_ppmv
         End Where
       Endif
     Endif

     If(coef_pt % nch4 > 0) Then
       If(njpnav < 7) Then
       ! Do nothing
       Else
         Where( pav(:,9,j) * ch4_mixratio_to_ppmv > 2._JPRB*ch4min )
           pav_k(:,9,j) = profiles_k(j) % ch4 * ch4_mixratio_to_ppmv
         End Where
       Endif
     Endif

     If(coef_pt % nco > 0) Then
       If(njpnav < 8) Then
       ! Do nothing
       Else
         Where( pav(:,10,j) * co_mixratio_to_ppmv > 2._JPRB*comin )
           pav_k(:,10,j) = profiles_k(j) % co * co_mixratio_to_ppmv
         End Where
       Endif
     Endif

     ! Fill surface data

     psav_k(1,j) = profiles_k(j) % s2m % t  
     psav_k(2,j) = profiles_k(j) % s2m % q * q_mixratio_to_ppmv
     psav_k(3,j) = profiles_k(j) % s2m % p 
     psav_k(4,j) = profiles_k(j) % s2m % u 
     psav_k(5,j) = profiles_k(j) % s2m % v 
     pav_k(nlevels,3,j) = profiles_k(j) % s2m % o * o3_mixratio_to_ppmv 

     pssv_k(1,j) = profiles_k(j) % skin % t  

     ! Fill cloud and other data

     pcv_k(1,j) = profiles_k(j) % ctp 
     pcv_k(2,j) = profiles_k(j) % cfraction 

  End Do

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_K',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_K
