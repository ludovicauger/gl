!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC_TL( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,          &
     & channels, lprofiles,                                       &
     & ppres,   pav,   psav,   pssv, ksurf, emissivity,   pcv,    &
     & ppres_tl,pav_tl,psav_tl,pssv_tl,     emissivity_tl,pcv_tl, &
     & pzenith, pazimuth, psolzenith, psolazimuth, plat, porog,   &
     & lcloud, linterp,                                           &
     & ptbclr,ptbclr_tl,ptbtot,ptbtot_tl)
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
  USE YOMLUN, ONLY : NULERR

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

  !
  Use parkind1, Only : jpim     ,jprb
  USE YOMANCS  , ONLY : RMDI

  IMPLICIT NONE

#include "rttov_tl.h"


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
  Real(Kind=jprb) , INTENT(in)    :: ppres_tl(nlevels,nprofiles)! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pav_tl(nlevels,njpnav+2,nprofiles)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: psav_tl(njpnsav,nprofiles)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: pssv_tl(njpnssv,nprofiles)    ! Surface skin variables
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pcv_tl(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)

  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]


  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: emissivity_tl(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus(nprofiles)  !  return flag 

  Real(Kind=jprb) , INTENT(out)   :: ptbclr(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbclr_tl(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbtot(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: ptbtot_tl(nchannels)! clear brightness temperatures (K)

! Local variables:

  Type( rttov_coef ), pointer        :: coef_pt          ! coefficients 
  Type(rttov_coef_scatt_ir), pointer :: coef_scatt_ir_pt !
  Type(rttov_optpar_ir), pointer     :: optp_pt          ! 

  Type(profile_type)          :: profiles(nprofiles)
  Type(radiance_type)         :: radiance
  Type(transmission_type)     :: transmission
  Type(profile_type)          :: profiles_tl(nprofiles)
  Type(radiance_type)         :: radiance_tl
  Type(transmission_type)     :: transmission_tl

  Integer(Kind=jpim) :: j,ilev

  Character (len=80) :: errMessage  
  Character (len=11)  :: NameOfRoutine = 'rttov_ec_tl'

  Logical :: calcemis  (nchannels)
  Logical :: addsun  
  Logical :: addaerosl


  Real(Kind=jprb), target :: p__p   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__t   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__q   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__o3  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__co2 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__clw (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__co  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__ch4 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p__n2o (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__p   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__t   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__q   (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__o3  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__co2 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__clw (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__co  (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__ch4 (nlevels,nprofiles)
  Real(Kind=jprb), target :: p_tl__n2o (nlevels,nprofiles)

  Real(Kind=jprb), Allocatable, Target :: p__cloud (:,:,:)
  Real(Kind=jprb), Allocatable, Target :: p__cfrac (:,:,:)
  Real(Kind=jprb), Allocatable, Target :: p_tl__cloud (:,:,:)
  Real(Kind=jprb), Allocatable, Target :: p_tl__cfrac (:,:,:)

  Real(Kind=jprb), target :: t__tau_total        (nchannels)
  Real(Kind=jprb), target :: t__tau_layers       (nlevels, nchannels)
  Real(Kind=jprb), target :: t_tl__tau_total        (nchannels)
  Real(Kind=jprb), target :: t_tl__tau_layers       (nlevels, nchannels)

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
  Real(Kind=jprb), target :: r_tl__overcast         (nlevels, nchannels)
  Real(Kind=jprb), target :: r_tl__clear            (nchannels)
  Real(Kind=jprb), target :: r_tl__cloudy           (nchannels)
  Real(Kind=jprb), target :: r_tl__total            (nchannels)
  Real(Kind=jprb), target :: r_tl__bt               (nchannels)
  Real(Kind=jprb), target :: r_tl__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r_tl__upclear          (nchannels)
  Real(Kind=jprb), target :: r_tl__dnclear          (nchannels)
  Real(Kind=jprb), target :: r_tl__reflclear        (nchannels)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',0,ZHOOK_HANDLE)

  errorstatus(:)  = 0
  Nullify(coef_pt)
  Nullify(coef_scatt_ir_pt)
  Nullify(optp_pt)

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

  If (  .Not. linterp .And. coef_pt%nlevels /= nlevels) Then
    errorstatus(:) = errorstatus_fatal
    Write( errMessage, &
     & '( "Number of input levels differs from coef file for ",i4,i4,i4)' ) &
     & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
    Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)    
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

    Return
  End If

  ! allocate model profiles atmospheric arrays with model levels dimension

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

  If ( lcloud ) Then
    Allocate(p__cloud(ncldtyp, nlevels, nprofiles))
    Allocate(p__cfrac(ncldtyp, nlevels, nprofiles))
    Allocate(p_tl__cloud(ncldtyp, nlevels, nprofiles))
    Allocate(p_tl__cfrac(ncldtyp, nlevels, nprofiles))
    Do j = 1, nprofiles
      profiles(j) % cloud    => p__cloud(:,:,j)
      profiles(j) % cfrac    => p__cfrac(:,:,j)
      profiles(j) % cld_data = .True.
      profiles(j) % idg = 4   ! IW -> eff diameter using McFarquar et al (2003)
      profiles(j) % ish = 2   ! Ice crystal shape: Aggregates

      profiles_tl(j) % cloud    => p_tl__cloud(:,:,j)
      profiles_tl(j) % cfrac    => p_tl__cfrac(:,:,j)
      profiles_tl(j) % cld_data = .True.
      profiles_tl(j) % idg = 4! IW -> eff diameter using McFarquar et al (2003)
      profiles_tl(j) % ish = 2! Ice crystal shape: Aggregates
    End Do
  Else
    Do j = 1, nprofiles
      profiles(j) % cld_data    = .False.
      profiles_tl(j) % cld_data = .False.
    End Do
  End If

  If(coef_pt % nco2 > 0) Then
    Do j = 1, nprofiles
       profiles(j) % co2 => p__co2(:,j)
       profiles_tl(j) % co2 => p_tl__co2(:,j)
    End Do
  Endif
  If(coef_pt % nn2o > 0) Then
    Do j = 1, nprofiles
       profiles(j) % n2o => p__n2o(:,j)
       profiles_tl(j) % n2o => p_tl__n2o(:,j)
    End Do
  Endif
  If(coef_pt % nco > 0) Then
    Do j = 1, nprofiles
       profiles(j) % co => p__co(:,j)
       profiles_tl(j) % co => p_tl__co(:,j)
    End Do
  Endif
  If(coef_pt % nch4 > 0) Then
    Do j = 1, nprofiles
       profiles(j) % ch4 => p__ch4(:,j)
       profiles_tl(j) % ch4 => p_tl__ch4(:,j)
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
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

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
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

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
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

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

     ! TL...

     profiles_tl(j) % nlevels = nlevels 
     profiles_tl(j) % p    (:) = ppres_tl(:,j)
     profiles_tl(j) % t    (:) = pav_tl(:,1,j)
     profiles_tl(j) % q    (:) = pav_tl(:,2,j) * q_mixratio_to_ppmv
     Where( pav(:,3,j) * o3_mixratio_to_ppmv >= 2._JPRB*o3min)
       profiles_tl(j) % o3   (:) = pav_tl(:,3,j) * o3_mixratio_to_ppmv
     ElseWhere
       profiles_tl(j) % o3   (:) = 0.0_JPRB
     End Where
     Where( pav(:,4,j) > clwmin)
       profiles_tl(j) % clw  (:) = pav_tl(:,4,j)
     ElseWhere
       profiles_tl(j) % clw  (:) = 0.0_JPRB
     End Where

     profiles_tl(j) % ozone_data = .true.
     profiles_tl(j) % clw_data   = profiles(j) % clw_data

     If ( lcloud ) Then
       profiles_tl(j) % cloud = 0.0_JPRB
       profiles_tl(j) % cfrac = 0.0_JPRB

       If(ksurf(j) == 1)Then
         ! Maritime stratus
         Where(pav(:,4,j) > 0.0_JPRB)
           profiles_tl(j) % cloud(2,:) = 100000._JPRB * rm/rgp * &
            &       pav_tl(:,4,j) * profiles(j) % p (:)/profiles(j) % t (:) + &
            &       pav(:,4,j) * profiles_tl(j) % p (:)/profiles(j) % t (:) - &
            &       pav(:,4,j) * profiles(j) % p (:)/profiles(j) % t (:)**2 * profiles_tl(j) % t (:)
           Where(pav(:,6,j) > 1._JPRB .OR. pav(:,6,j) < 0._JPRB )
             profiles_tl(j) % cfrac(2,:) = 0._JPRB
           ElseWhere
             profiles_tl(j) % cfrac(2,:) = pav_tl(:,6,j)
           End Where 
         End Where
       Else
         ! Continental stratus
         Where(pav(:,4,j) > 0.0_JPRB)
           profiles_tl(j) % cloud(1,:) = 100000._JPRB * rm/rgp * &
            &       pav_tl(:,4,j) * profiles(j) % p (:)/profiles(j) % t (:) + &
            &       pav(:,4,j) * profiles_tl(j) % p (:)/profiles(j) % t (:) - &
            &       pav(:,4,j) * profiles(j) % p (:)/profiles(j) % t (:)**2 * profiles_tl(j) % t (:)
           Where(pav(:,6,j) > 1._JPRB .OR. pav(:,6,j) < 0._JPRB )
             profiles_tl(j) % cfrac(1,:) = 0._JPRB
           ElseWhere
             profiles_tl(j) % cfrac(1,:) = pav_tl(:,6,j)
           End Where 
         End Where
       End If

       ! Cirrus
       ! As long as RTTOV can't deal with mixed phase in one layer, use ice only where
       ! it is just ice
       Where(pav(:,5,j) > 0.0_JPRB .And. pav(:,4,j) <= 0.0_JPRB)
         profiles_tl(j) % cloud(6,:) = 100000._JPRB * rm/rgp * &
          &       pav_tl(:,5,j) * profiles(j) % p (:)/profiles(j) % t (:) + &
          &       pav(:,5,j) * profiles_tl(j) % p (:)/profiles(j) % t (:) - &
          &       pav(:,5,j) * profiles(j) % p (:)/profiles(j) % t (:)**2 * profiles_tl(j) % t (:)
         Where(pav(:,6,j) > 1._JPRB .OR. pav(:,6,j) < 0._JPRB )
           profiles_tl(j) % cfrac(6,:) = 0._JPRB
         ElseWhere
           profiles_tl(j) % cfrac(6,:) = pav_tl(:,6,j)
         End Where 
       End Where
     End If

     If(coef_pt % nco2 > 0) Then
       If(njpnav < 5) Then
         profiles_tl(j) % co2  (:) = 0.0_JPRB
       Else
         profiles_tl(j) % co2  (:) = pav_tl(:,7,j) * co2_mixratio_to_ppmv
         Where( pav(:,7,j) * co2_mixratio_to_ppmv < 2._JPRB*co2min ) &
          &  profiles_tl(j) % co2  (:) = 0.0_JPRB
       Endif
       profiles_tl(j) % co2_data   = .true.
     Else
       profiles_tl(j) % co2_data   = .false.
     Endif

     If(coef_pt % nn2o > 0) Then
       If(njpnav < 6) Then
         errorstatus(:) = errorstatus_fatal
         Write( errMessage, &
          & '( "Coef file needs N2O for ",i4,i4,i4)' ) &
          & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
         Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

         Return
       Else
         profiles_tl(j) % n2o  (:) = pav_tl(:,8,j) * n2o_mixratio_to_ppmv
         Where( pav(:,8,j) * n2o_mixratio_to_ppmv < 2._JPRB*n2omin ) &
          &  profiles_tl(j) % n2o  (:) = 0.0_JPRB
       Endif
       profiles_tl(j) % n2o_data   = .true.
     Else
       profiles_tl(j) % n2o_data   = .false.
     Endif

     If(coef_pt % nch4 > 0) Then
       If(njpnav < 7) Then
         errorstatus(:) = errorstatus_fatal
         Write( errMessage, &
          & '( "Coef file needs CH4 for ",i4,i4,i4)' ) &
          & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
         Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

         Return
       Else
         profiles_tl(j) % ch4  (:) = pav_tl(:,9,j) * ch4_mixratio_to_ppmv
         Where( pav(:,9,j) * ch4_mixratio_to_ppmv < 2._JPRB*ch4min ) &
          &  profiles_tl(j) % ch4  (:) = 0.0_JPRB
       Endif
       profiles_tl(j) % ch4_data   = .true.
     Else
       profiles_tl(j) % ch4_data   = .false.
     Endif

     If(coef_pt % nco > 0) Then
       If(njpnav < 8) Then
         errorstatus(:) = errorstatus_fatal
         Write( errMessage, &
          & '( "Coef file needs CO for ",i4,i4,i4)' ) &
          & coef_pt%id_platform,coef_pt%id_sat,coef_pt%id_inst
         Call Rttov_ErrorReport (errorstatus_fatal, errMessage, NameOfRoutine)
         IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

         Return
       Else
         profiles_tl(j) % co  (:) = pav_tl(:,10,j) * co_mixratio_to_ppmv
         Where( pav(:,10,j) * co_mixratio_to_ppmv < 2._JPRB*comin ) &
          &  profiles_tl(j) % co  (:) = 0.0_JPRB
       Endif
       profiles_tl(j) % co_data   = .true.
     Else
       profiles_tl(j) % co_data   = .false.
     Endif

     ! Fill surface data
     
     profiles_tl(j) % s2m % t = psav_tl(1,j)
     profiles_tl(j) % s2m % q = psav_tl(2,j) * q_mixratio_to_ppmv
     profiles_tl(j) % s2m % p = psav_tl(3,j)
     profiles_tl(j) % s2m % u = psav_tl(4,j)
     profiles_tl(j) % s2m % v = psav_tl(5,j)
     profiles_tl(j) % s2m % o = pav_tl(nlevels,3,j) * o3_mixratio_to_ppmv ! doesn't seem to be used 

     profiles_tl(j) % skin % t = pssv_tl(1,j)
     profiles_tl(j) % skin % fastem(1)  = 0.0_JPRB
     profiles_tl(j) % skin % fastem(2)  = 0.0_JPRB
     profiles_tl(j) % skin % fastem(3)  = 0.0_JPRB
     profiles_tl(j) % skin % fastem(4)  = 0.0_JPRB
     profiles_tl(j) % skin % fastem(5)  = 0.0_JPRB
     profiles_tl(j) % skin % surftype   = ksurf(j)
     profiles_tl(j) % skin % watertype  = watertype_ocean_water ! doesn't get used

     ! Fill cloud and other data

     profiles_tl(j) % ctp            = pcv_tl(1,j)
     profiles_tl(j) % cfraction      = pcv_tl(2,j)

     profiles_tl(j) % zenangle       = 0.0_JPRB
     profiles_tl(j) % azangle        = 0.0_JPRB
     profiles_tl(j) % latitude       = 0.0_JPRB
     profiles_tl(j) % elevation      = 0.0_JPRB   ! km

     profiles_tl(j) % addsolar  = .False.
     profiles_tl(j) % addrefrac = .False.  ! Could set to true I think
     profiles_tl(j) % aer_data = .False.
     profiles_tl(j) % addwatrcl = .False.

  End Do

  transmission % tau_total       => t__tau_total
  transmission % tau_layers      => t__tau_layers
  transmission_tl % tau_total    => t_tl__tau_total
  transmission_tl % tau_layers   => t_tl__tau_layers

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
  radiance_tl % clear    => r_tl__clear
  radiance_tl % cloudy   => r_tl__cloudy
  radiance_tl % total    => r_tl__total
  radiance_tl % bt       => r_tl__bt
  radiance_tl % bt_clear => r_tl__bt_clear
  radiance_tl % upclear  => r_tl__upclear
  radiance_tl % dnclear  => r_tl__dnclear
  radiance_tl % reflclear=> r_tl__reflclear
  radiance_tl % overcast => r_tl__overcast

  Do j = 1,nchannels
     calcemis(j) = .false.
     If( emissivity(j)  > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity(j)  < .01_JPRB ) calcemis(j) = .true.
  End Do

  addsun    = .False.
  addaerosl = .False.
  call rttov_tl( &
      & errorstatus,     &! out
      & nprofiles,       &! in
      & nchannels,       &! in
      & channels,        &! in
      & lprofiles,       &! in
      & linterp,         &! in
      & profiles,        &! in 
      & profiles_tl,     &! in 
      & coef_pt,         &! in
      & coef_scatt_ir_pt,&! in
      & optp_pt,         &! in
      & addsun,          &! in
      & addaerosl,       &! in
      & lcloud,          &! in
      & calcemis,        &! in
      & emissivity,      &! inout
      & emissivity_tl,   &! inout
      & transmission,    &! inout
      & transmission_tl, &! inout
      & radiance,        &! inout 
      & radiance_tl )     ! inout 

  ! Prepare output

  ptbclr    = radiance % bt_clear
  ptbclr_tl = radiance_tl % bt_clear
  ptbtot    = radiance % bt
  ptbtot_tl = radiance_tl % bt

  If ( lcloud ) Then
    Deallocate(p__cloud)
    Deallocate(p_tl__cloud)
    Deallocate(p__cfrac)
    Deallocate(p_tl__cfrac)
  End If


  IF (LHOOK) CALL DR_HOOK('RTTOV_EC_TL',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC_TL
