!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC( &
     & errorstatus, ksat, nchannels, nprofiles, nlevels,       &
     & channels, lprofiles,                                    &
     & ppres,pav, psav, pssv, ksurf, emissivity, pcv,          &
     & pzenith, pazimuth, psolzenith, psolazimuth, plat, porog,&
     & lcloud, linterp,ltracer,                                &
     & ptbclr, pradclr, ptbtot, pradtot, pradcld, pradcldlev,  &
     & tau, tausfc, lretr_emis_tskin, pobs, pvarout)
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
     & gas_id_ch4, &
     & gas_id_co, &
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
    & temp 
! temp is thread private, so we need to add an OpenMP directive prefix,
! in order for xlf_wrap to enable -qsmp=omp
!$

  !
  Use parkind1, Only : jpim     ,jprb
  USE YOMANCS  , ONLY : RMDI

  IMPLICIT NONE

#include "rttov_calcbt_basic.h"
#include "rttov_calcrad_basic.h"
#include "rttov_direct.h"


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
  Integer(Kind=jpim) , INTENT(in) :: ksurf(nprofiles)      ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,nprofiles)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pzenith(nprofiles)! Local satellite zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pazimuth(nprofiles)! Local satellite azimuth angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolzenith(nprofiles)! Solar zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: psolazimuth(nprofiles)! Solar azimuth angle (deg)

  Real(Kind=jprb) , INTENT(in)    :: plat(nprofiles)   ! Latitude [deg]
  Real(Kind=jprb) , INTENT(in)    :: porog(nprofiles)  ! Orography [m]


  LOGICAL, INTENT(in) :: lcloud      ! switch for cloud computations
  LOGICAL, INTENT(in) :: linterp     ! switch for internal RTTOV interpolation
  LOGICAL, DIMENSION(4), INTENT(in) :: ltracer   ! switch for tracers

  ! Array arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: emissivity(nchannels)!  surface emissivities

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out):: errorstatus(nprofiles)  !  return flag 

  Real(Kind=jprb) , INTENT(out)   :: ptbclr(nchannels)! clear brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: pradclr(nchannels)! clear radiances (mw/cm-1/ster/sq.m)
  Real(Kind=jprb) , INTENT(out)   :: ptbtot(nchannels)! total brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)   :: pradtot(nchannels)!total radiance mw/m2/sr/cm-1
  Real(Kind=jprb) , INTENT(out)   :: pradcld(nchannels) ! 100% cloudy radiance at given
                                                !   cloud top in mw/m2/sr/cm-1
  Real(Kind=jprb) , INTENT(out)   :: pradcldlev(nlevels,nchannels) 
    ! 100% cloudy radiance for each level

  Real(Kind=jprb) , INTENT(out)    :: tau(nlevels,nchannels)  ! transmittance from each 
                                                !   standard pressure level
  Real(Kind=jprb) , INTENT(out)    :: tausfc(nchannels)      ! transmittance from surface
  Real(Kind=jprb) , INTENT(in)     :: pobs(nchannels) !   Observed TB
  Real(Kind=jprb) , INTENT(out)    :: pvarout(4,nchannels)
  Logical, INTENT(in)   :: lretr_emis_tskin  ! switch for emis/tskin retrievals


! Local variables:

  Type( rttov_coef ), pointer        :: coef_pt          ! coefficients 
  Type(rttov_coef_scatt_ir), pointer :: coef_scatt_ir_pt !
  Type(rttov_optpar_ir), pointer     :: optp_pt          ! 

  Type(profile_type)          :: profiles(nprofiles)
  Type(radiance_type)         :: radiance
  Type(transmission_type)     :: transmission

  Integer(Kind=jpim) :: j,ilev, iprof

  Character (len=80) :: errMessage  
  Character (len=8)  :: NameOfRoutine = 'rttov_ec'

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

  Real(Kind=jprb), target :: p__cloud (ncldtyp, nlevels, nprofiles)
  Real(Kind=jprb), target :: p__cfrac (ncldtyp, nlevels, nprofiles)


  Real(Kind=jprb), target :: t__tau_total        (nchannels)
  Real(Kind=jprb), target :: t__tau_layers       (nlevels, nchannels)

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

  Real(Kind=jprb)         :: tbcosmic(nchannels)
  Real(Kind=jprb)         :: radcosmic(nchannels)
  Real(Kind=jprb)         :: radobs(nchannels)
  Real(Kind=jprb)         :: radskin(nchannels)
  Real(Kind=jprb)         :: ee, em, ss, ss1, ss2, em1, em2, rup, rdn, rco, rts, rtb, trans,tttt
  Integer(Kind=jpim) :: inearestlev_surf(nprofiles)
  Integer(Kind=jpim) :: n

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC',0,ZHOOK_HANDLE)

  errorstatus(:)  = 0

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
    IF (LHOOK) CALL DR_HOOK('RTTOV_EC',1,ZHOOK_HANDLE)

    Return
  End If


  ! allocate model profiles atmospheric arrays with model levels dimension

  Do j = 1, nprofiles
     profiles(j) % p   => p__p  (:,j)
     profiles(j) % t   => p__t  (:,j)
     profiles(j) % q   => p__q  (:,j)
     profiles(j) % o3  => p__o3 (:,j)
     profiles(j) % clw => p__clw(:,j)
  End Do

  If ( lcloud ) Then
    Do j = 1, nprofiles
      profiles(j) % cloud    => p__cloud(:,:,j)
      profiles(j) % cfrac    => p__cfrac(:,:,j)
      profiles(j) % cld_data = .True.
      profiles(j) % idg = 4   ! IW -> eff diameter using McFarquar et al (2003)
      profiles(j) % ish = 2   ! Ice crystal shape: Aggregates
    End Do
  Else
    Do j = 1, nprofiles
      profiles(j) % cld_data = .False.
    End Do
  End If

  If(coef_pt % nco2 > 0) Then
    Do j = 1, nprofiles
       profiles(j) % co2 => p__co2(:,j)
    End Do
  Endif
  If(coef_pt % nn2o > 0) Then
    Do j = 1, nprofiles
       profiles(j) % n2o => p__n2o(:,j)
    End Do
  Endif
  If(coef_pt % nco > 0) Then
    Do j = 1, nprofiles
       profiles(j) % co => p__co(:,j)
    End Do
  Endif
  If(coef_pt % nch4 > 0) Then
    Do j = 1, nprofiles
       profiles(j) % ch4 => p__ch4(:,j)
    End Do
  Endif


  ! Fill upper air data

  Do j = 1, nprofiles
     profiles(j) % nlevels = nlevels 
     profiles(j) % p    (:) = ppres(:,j)
     profiles(j) % t    (:) = pav(:,1,j)
     profiles(j) % q    (:) = pav(:,2,j) * q_mixratio_to_ppmv
     profiles(j) % o3   (:) = pav(:,3,j) * o3_mixratio_to_ppmv
     ! Reset to 2*o3min ("2*" in order to avoid round-off errors when
     ! RTTOV interpolation is used)
     Where( profiles(j) % o3 (:) < 2._JPRB*o3min ) &
      &           profiles(j) % o3 (:) = 2._JPRB*o3min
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
  End Do

  transmission % tau_total       => t__tau_total
  transmission % tau_layers      => t__tau_layers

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

  Do j = 1,nchannels
     calcemis(j) = .false.
     If( emissivity(j)  > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity(j)  < .01_JPRB ) calcemis(j) = .true.
  End Do

  addsun    = .False.
  addaerosl = .False.
  call rttov_direct( &
      & errorstatus,     &! out
      & nprofiles,       &! in
      & nchannels,       &! in
      & channels,        &! in
      & lprofiles,       &! in
      & linterp,         &! in
      & profiles,        &! in 
      & coef_pt,         &! in
      & coef_scatt_ir_pt,&! in
      & optp_pt,         &! in
      & addsun,          &! in
      & addaerosl,       &! in
      & lcloud,          &! in
      & calcemis,        &! in
      & emissivity,      &! inout
      & transmission,    &! inout
      & radiance,        &! inout 
      & temp )            ! inout


  ! Prepare output

  ptbclr  = radiance % bt_clear
  pradclr = radiance % clear

  ptbtot  = radiance % bt
  pradtot = radiance % total

  pradcld = radiance % cloudy

  tausfc = transmission % tau_total
  Do ilev = 1 , nlevels
    pradcldlev(ilev,:) = radiance % overcast (ilev,:)
    tau(ilev,:)        = transmission % tau_layers(ilev,:)
  End Do

  ! Emissivity / skin temperature retrievals

  If ( lretr_emis_tskin ) Then
    Do j = 1,nprofiles
      inearestlev_surf(j:j) = Maxloc(profiles(j) % p, &
       &                        profiles(j) % p < profiles(j) % s2m % p) + 1
      If(inearestlev_surf(j) > nlevels) inearestlev_surf(j) = nlevels
    End Do

    tbcosmic = tcosmic
    Call rttov_calcrad_basic( &
        & nchannels,      &! in
        & channels,       &! in
        & coef_pt,        &! in
        & tbcosmic,       &! in
        & radcosmic )      ! out

    Call rttov_calcrad_basic( &
        & nchannels,      &! in
        & channels,       &! in
        & coef_pt,        &! in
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

      If ((rtb /= RMDI).AND.(trans.gt.0.5)) Then 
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
      & nchannels,      &! in
      & channels,       &! in
      & coef_pt,        &! in
      & radskin,        &! in
      & pvarout(1,:)  ) ! out
  EndIf

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC
