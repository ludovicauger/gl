!+ Fast radiative transfer model.
!
SUBROUTINE RTTOV_EC &
     & (knch,knpf, klenpf, ppres, pangl, pangs,  ksurf, ksat, knchpf      ,   &
     & kchan, kprof, pav, psav, pssv, pcv, pemis, ifail, prad, ptb, radov, &
     & rado, tau, tausfc, lcloud, &
     & nfrequencies, nchannels, nbtout)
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
!        17/05/2006  Fix bug in polarisation indexing (N Bormann)
!        25/08/2006  Extract test/loop for target assigment for NEC (E Sevault)
!
! Code Description:
!   Language:          Fortran 90.
!   Software Standards: "European Standards for Writing and
!     Documenting Exchangeable Fortran 90 Code".
!     31/01/2001  More cloud computations. stored in radov (F. Chevallier)
! Declarations:
! Modules used:
!
  Use rttov_const, only :   &
     & errorstatus_fatal   ,&
     & errorstatus_warning ,&
     & errorstatus_success ,&
     & sensor_id_mw        ,&
     & npolar_return

  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_types, only : &
    & rttov_coef     ,&
    & profile_type   ,&
    & transmission_type  ,&
    & radiance_type 

  USE MOD_CPARAM, ONLY : &
  ! Imported Scalar Variables with intent (in):
  & njpnsat  ,   &! Total max sats to be used
  & njplev   ,   &! No. of pressure levels
  & njpnav   ,   &! No. of profile variables
  & njpnsav  ,   &! No. of surface air variables
  & njpnssv  ,   &! No. of skin variables
  & njpncv   ,   &! No. of cloud variables
  & q_mixratio_to_ppmv  ,&
  & o3_mixratio_to_ppmv ,&
  & co2_mixratio_to_ppmv ,&
  & coef 
  !
  Use parkind1, Only : jpim     ,jprb

  IMPLICIT NONE

#include "rttov_direct.h"
#include "rttov_errorhandling.h"


  ! Subroutine arguments
  ! Scalar arguments with intent(in):

  Integer(Kind=jpim) , INTENT(in) :: knch(knpf)     ! Number of channels
  Integer(Kind=jpim) , INTENT(in) :: knpf           ! Number of profiles
  Integer(Kind=jpim) , INTENT(in) :: klenpf         ! Length of input  profile vectors 
  Integer(Kind=jpim) , INTENT(in) :: ksat           ! Satellite index (see rttvi)
  Integer(Kind=jpim) , INTENT(in) :: knchpf         ! Number of input  channels   
                                                    !    (= channels used * profiles) 
  Integer(Kind=jpim), INTENT(in)  :: nbtout
  Integer(Kind=jpim), INTENT(in)  :: nchannels      ! Number of internal radiances
  Integer(Kind=jpim), INTENT(in)  :: nfrequencies   ! Number of output frequencies
  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations

  ! Array  arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: kchan(knchpf)    ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: kprof(knchpf)    ! Profiles indices
  Integer(Kind=jpim) , INTENT(in) :: ksurf(knpf)      ! Surface type index
  Real(Kind=jprb)    , INTENT(in) :: ppres(njplev)    ! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors


  Real(Kind=jprb) , INTENT(in)    :: pangl(knpf)    ! Satellite local zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pangs(knpf)    ! Solar zenith angle at surface (deg)
  Real(Kind=jprb) , INTENT(in)    :: pav(njplev,njpnav,knpf)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: psav(njpnsav,knpf)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: pssv(njpnssv,knpf)    ! Surface skin variables
  Real(Kind=jprb) , INTENT(in)    :: pcv(njpncv,knpf)      ! Cloud variables

  ! Array  arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: pemis(knchpf      )         !  surface emissivities

  ! Scalar arguments with intent(out):

  ! Array  arguments with intent(out):
  Integer(Kind=jpim) , INTENT(out) :: ifail(knpf,njpnsat)  !  return flag 
              !     0 = input profile OK
              ! 11-19 = outside profile limits
              !    11 =  temp profile
              !    12 =  specific humidity profile
              !    13 =  ozone profile
              !    14 =  surface temp profile
              !    15 =  surface specific humidity profile
              !    16 =  surface wind 
              ! 20-29 = unphysical profile 
              !    20 =  input pressure levels wrong
              !    21 =  temp profile
              !    22 =  specific humidity profile
              !    23 =  ozone profile
              !    24 =  surface temp profile
              !    25 =  surface specific humidity profile
              !    26 =  surface wind 
              !    27 =  surface pressure

  Real(Kind=jprb) , INTENT(out)    :: prad(knchpf      )         ! radiances (mw/cm-1/ster/sq.m)
  Real(Kind=jprb) , INTENT(out)    :: ptb(knchpf      )          ! brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)    :: rado(knchpf      )         ! overcast radiance at given
                                                !   cloud top in mw/m2/sr/cm-1
  Real(Kind=jprb) , INTENT(out)    :: radov(knchpf      ,2*njplev+2) 
    ! RT quantities for possible cloud computations outside RTTOV, 
    !   in mw/m2/sr/cm-1 :
    ! radov (:,1:njplev)          : overcast radiance at given cloud top 
    ! radov (:,njplev+1,2*njplev) : contribution to radiance of
    !                               downward cloud emission at given cloud top 
    ! radov (:,2*njplev+1)        : clear-sky radiance without reflection term
    ! radov (:,2*njplev+2)        : reflected clear-sky downwelling radiance 

  Real(Kind=jprb) , INTENT(out)    :: tau(knchpf      ,njplev)  ! transmittance from each 
                                                !   standard pressure level
  Real(Kind=jprb) , INTENT(out)    :: tausfc(knchpf      )      ! transmittance from surface




! Local arrays:

  Type( rttov_coef ), pointer :: coef_pointer         ! coefficients 
  Type(profile_type)          :: profiles(knpf)
  Type(radiance_type)         :: radiance
  Type(transmission_type)     :: transmission


  Integer(Kind=jpim) :: errorstatus(knpf)
  Integer(Kind=jpim) :: i,ibtout,jch,nch,j,jpol,ilev

  Integer(Kind=jpim) :: polarisations (nchannels, 3)
  Integer(Kind=jpim) :: channels      (nfrequencies)
  Integer(Kind=jpim) :: lprofiles     (nfrequencies)

  Real(Kind=jprb)    :: pol_id                                   

  Real(Kind=jprb)    :: emissivity       (nchannels)
  Real(Kind=jprb)    :: input_emissivity (nchannels)

  Character (len=8)               :: NameOfRoutine = 'rttov_ec'

  Logical :: calcemis  (nchannels)


  Real(Kind=jprb), target :: p__p   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__t   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__q   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__o3  (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__co2 (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__clw (coef(ksat)%nlevels,knpf)

  Real(Kind=jprb), target :: t__tau_surf         (nchannels)
  Real(Kind=jprb), target :: t__tau_layer        (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: t__od_singlelayer   (coef(ksat)%nlevels, nchannels)

  Real(Kind=jprb), target :: r__overcast         (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: r__downcld          (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: r__clear_out        (nbtout)
  Real(Kind=jprb), target :: r__out              (nbtout)
  Real(Kind=jprb), target :: r__out_clear        (nbtout)
  Real(Kind=jprb), target :: r__total_out        (nbtout)
  Real(Kind=jprb), target :: r__clear            (nchannels)
  Real(Kind=jprb), target :: r__cloudy           (nchannels)
  Real(Kind=jprb), target :: r__total            (nchannels)
  Real(Kind=jprb), target :: r__bt               (nchannels)
  Real(Kind=jprb), target :: r__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r__upclear          (nchannels)
  Real(Kind=jprb), target :: r__dnclear          (nchannels)
  Real(Kind=jprb), target :: r__reflclear        (nchannels)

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
  coef_pointer => coef(ksat)


  ! total number of channels
  ! Memory allocation for RTTOV_Direct
  !-----------------------------------

  Do j = 1, knpf
     ! allocate model profiles atmospheric arrays with model levels dimension
     profiles(j) % p   => p__p  (:,j)
     profiles(j) % t   => p__t  (:,j)
     profiles(j) % q   => p__q  (:,j)
     profiles(j) % o3  => p__o3 (:,j)
     profiles(j) % clw => p__clw(:,j)
  End Do

  if(coef(ksat) % nco2 > 0) then
    Do j = 1, knpf
       profiles(j) % co2 => p__co2(:,j)
    End Do
  endif

  Do j = 1, knpf
     profiles(j) % nlevels =  coef(ksat) % nlevels 
     profiles(j) % p    (:) = ppres(:)
     profiles(j) % t    (:) = pav(:,1,j)
     profiles(j) % q    (:) = pav(:,2,j) * q_mixratio_to_ppmv
     profiles(j) % o3   (:) = pav(:,3,j) * o3_mixratio_to_ppmv
     profiles(j) % clw  (:) = pav(:,4,j)
     if(coef(ksat) % nco2 > 0) then
       if(njpnav < 5) then
         profiles(j) % co2  (:) = 377.0_JPRB
       else
         profiles(j) % co2  (:) = pav(:,5,j) * co2_mixratio_to_ppmv
       endif
     endif
     profiles(j) % ozone_data = .true.
     if(coef(ksat) % nco2 > 0) then
       profiles(j) % co2_data   = .true.
     else
       profiles(j) % co2_data   = .false.
     endif
     profiles(j) % clw_data   = profiles(j) % clw(1) > 0.0_JPRB
     profiles(j) % s2m % t = psav(1,j)
     profiles(j) % s2m % q = psav(2,j) * q_mixratio_to_ppmv
     profiles(j) % s2m % p = psav(3,j)
     profiles(j) % s2m % u = psav(4,j)
     profiles(j) % s2m % v = psav(5,j)
     profiles(j) % skin % t       = pssv(1,j)
     !       profiles(j) % skin % fastem  = pssv(2:6,j)
     profiles(j) % skin % fastem(1)  = 0.0_JPRB
     profiles(j) % skin % fastem(2)  = 0.0_JPRB
     profiles(j) % skin % fastem(3)  = 0.0_JPRB
     profiles(j) % skin % fastem(4)  = 0.0_JPRB
     profiles(j) % skin % fastem(5)  = 0.0_JPRB
     profiles(j) % skin % surftype= ksurf(j)
     profiles(j) % ctp            = pcv(1,j)
     profiles(j) % cfraction      = pcv(2,j)
     profiles(j) % zenangle       = pangl(j)
     profiles(j) % azangle        =  0.0_JPRB
  End Do

  transmission % tau_surf       => t__tau_surf
  transmission % tau_layer      => t__tau_layer
  transmission % od_singlelayer => t__od_singlelayer

  radiance % overcast    => r__overcast
  radiance % downcld     => r__downcld
  radiance % clear_out   => r__clear_out
  radiance % out         => r__out
  radiance % out_clear   => r__out_clear
  radiance % total_out   => r__total_out
  radiance % clear       => r__clear
  radiance % cloudy      => r__cloudy
  radiance % total       => r__total
  radiance % bt          => r__bt
  radiance % bt_clear    => r__bt_clear
  radiance % upclear     => r__upclear
  radiance % dnclear     => r__dnclear
  radiance % reflclear   => r__reflclear

     ! Build the list of channels/profiles indices
  input_emissivity(:) = pemis(:)
  Call rttov_setupindex_ec (nfrequencies, kchan, nchannels, coef(ksat ),  &
   & input_emissivity,polarisations,emissivity)
  !

  ! save input values of emissivities for all calculations
  ! calculate emissivity where the input emissivity value is less than 0.01
  !  calcemis(:) = emissivity(:) < 0.01_JPRB

  ! initialise downwelling radiance in case of 
  ! "not cloudy" calculation condition
  radiance % downcld(:,:) = 0._JPRB


  Do j = 1,nchannels
     calcemis(j) = .false.
     If( emissivity(j)  > 1.5_JPRB ) calcemis(j) = .true.
     If( emissivity(j)  < .01_JPRB ) calcemis(j) = .true.
  End Do



  call rttov_direct( &
   & errorstatus,    &! out
   & nfrequencies,   &! in
   & nchannels,      &! in
   & nbtout,         &! in 
   & knpf,           &! in
   & kchan,          &! in
   & polarisations,  &! in
   & kprof,          &! in
   & profiles,       &! in
   & coef_pointer,   &! in
   & lcloud,         &! in
   & calcemis,      &! in
   & emissivity,     &! inout
   & transmission,   &! out
   & radiance  )      ! inout 

  Do j = 1, knpf
     If( errorstatus(j) == errorstatus_fatal ) then
        ifail(j,:) = 20 ! unphysical profile 
     Else If( errorstatus(j) == errorstatus_warning ) then
        ifail(j,:) = 11 ! outside profile limits 
     Else
        ifail(j,:) = 0
     End If
  End Do

  ptb(:)   = radiance % out(:)

  If( coef(ksat) % id_sensor == sensor_id_mw) then
     Do j=1,nchannels
        jpol = polarisations(j,2)
        prad(jpol)  = radiance % total(j)
        rado(jpol)  = radiance % cloudy(j)
        tausfc(jpol) = transmission % tau_surf(j)

        radov(jpol,2*njplev+2)         = radiance % reflclear(j)
        radov(jpol,2*njplev+1)         = radiance % upclear  (j)

        Do ilev = 1 , njplev 
           radov(jpol,ilev    )           = radiance % overcast (ilev,j)
           radov(jpol,njplev+ilev      )  = radiance % downcld  (ilev,j)
           tau(jpol,ilev)                 = transmission % tau_layer(ilev,j)
        End Do
     End Do
  Else
     Do j=1,nfrequencies
        prad(j)  = radiance % total(j)
        rado(j)  = radiance % cloudy(j)
        tausfc(j) = transmission % tau_surf(j)
        
        radov(j,2*njplev+2)         = radiance % reflclear(j)
        radov(j,2*njplev+1)         = radiance % upclear  (j)

        Do ilev = 1 , njplev
           radov(j,ilev    )           = radiance % overcast (ilev,j)
           radov(j,njplev+ilev      )  = radiance % downcld  (ilev,j)
           tau(j,ilev)                 = transmission % tau_layer(ilev,j)
        End Do
     End Do
  Endif

  pemis(:)=emissivity(:)

  IF (LHOOK) CALL DR_HOOK('RTTOV_EC',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOV_EC
