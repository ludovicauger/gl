!+ Fast radiative transfer model.
!
SUBROUTINE RTTOVAD &
     & (knch,knpf, klenpf, ppres, pangl, pangs, ksurf, ksat, knchpf,       &
     & kchan, kprof,                                                       &
     & pav, psav, pssv, pcv, pemis,                                        &
     & pav_d, psav_d, pssv_d, pcv_d, pemis_d,                              &
     & ifail,                                                              &
     & prad, ptb, radov,                                                   &
     & prad_d, ptb_d, radov_d,                                             &
     & rado,   tau, tausfc,                                                &
     & rado_d, tau_d, tausfc_d, lcloud,                                    & 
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
!  1.0   04/12/2003  Optimisation (J Hague and D Salmond ECMWF)
!        10/05/2004  Update interface to RTTOV8 rttov_ad (D.Salmond)
!        17/05/2006  Fix bug in polarisation indexing (N Bormann)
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
     & sensor_id_mw        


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

#include "rttov_ad.h"
#include "rttov_errorhandling.h"

  ! Subroutine arguments
  ! Scalar arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: knch(knpf)     ! Number of channels
  Integer(Kind=jpim) , INTENT(in) :: knpf           ! Number of profiles
  Integer(Kind=jpim) , INTENT(in) :: klenpf         ! Length of input  profile vectors 
  Integer(Kind=jpim) , INTENT(in) :: ksat           ! Satellite index (see rttvi)
  Integer(Kind=jpim) , INTENT(in) :: knchpf         ! Number of output radiances
                                         !    (= channels used * profiles) 
  LOGICAL, INTENT(in) :: lcloud          ! switch for cloud computations

  ! Array  arguments with intent(in):
  Integer(Kind=jpim) , INTENT(in) :: kchan(knchpf)  ! Channel indices
  Integer(Kind=jpim) , INTENT(in) :: kprof(knchpf)  ! Profiles indices
  Integer(Kind=jpim) , INTENT(in) :: ksurf(knpf)    ! Surface type index
  Real(Kind=jprb) , INTENT(in)    :: ppres(njplev)  ! Pressure levels (hpa) of 
                                         !   atmospheric profile vectors

  Real(Kind=jprb) , INTENT(in)    :: pangl(knpf)    ! Satellite local zenith angle (deg)
  Real(Kind=jprb) , INTENT(in)    :: pangs(knpf)    ! Solar zenith angle at surface (deg)
  Real(Kind=jprb) , INTENT(inout)    :: pav(njplev,njpnav,knpf)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(in)    :: pav_d(njplev,njpnav,knpf)! Atmosp. profile variables
  Real(Kind=jprb) , INTENT(inout)    :: psav(njpnsav,knpf)    ! Surface air variables
  Real(Kind=jprb) , INTENT(in)    :: psav_d(njpnsav,knpf)    ! Surface air variables
  Real(Kind=jprb) , INTENT(inout)    :: pssv(njpnssv,knpf)    ! Surface skin variables
  Real(Kind=jprb) , INTENT(in)    :: pssv_d(njpnssv,knpf)    ! Surface skin variables
  Real(Kind=jprb) , INTENT(inout)    :: pcv(njpncv,knpf)      ! Cloud variables
  Real(Kind=jprb) , INTENT(in)    :: pcv_d(njpncv,knpf)      ! Cloud variables

  ! Array  arguments with intent(inout):
  Real(Kind=jprb) , INTENT(inout) :: pemis(knchpf)         !  surface emissivities
  Real(Kind=jprb) , INTENT(inout) :: pemis_d(knchpf)         !  surface emissivities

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

  Real(Kind=jprb) , INTENT(out)    :: prad(knchpf)         ! radiances (mw/cm-1/ster/sq.m)
  Real(Kind=jprb) , INTENT(in)     :: ptb(knchpf)          ! brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)    :: rado(knchpf)         ! overcast radiance at given
  Real(Kind=jprb) , INTENT(out)    :: radov(knchpf,2*njplev+2) 
  Real(Kind=jprb) , INTENT(out)    :: prad_d(knchpf)         ! radiances (mw/cm-1/ster/sq.m)
  Real(Kind=jprb) , INTENT(out)    :: ptb_d(knchpf)          ! brightness temperatures (K)
  Real(Kind=jprb) , INTENT(out)    :: rado_d(knchpf)         ! overcast radiance at given
  Real(Kind=jprb) , INTENT(out)    :: radov_d(knchpf,2*njplev+2) 
                                                !   cloud top in mw/m2/sr/cm-1
    ! RT quantities for possible cloud computations outside RTTOV, 
    !   in mw/m2/sr/cm-1 :
    ! radov (:,1:njplev)          : overcast radiance at given cloud top 
    ! radov (:,njplev+1,2*njplev) : contribution to radiance of
    !                               downward cloud emission at given cloud top 
    ! radov (:,2*njplev+1)        : clear-sky radiance without reflection term
    ! radov (:,2*njplev+2)        : reflected clear-sky downwelling radiance 

  Real(Kind=jprb) , INTENT(out)    :: tau(knchpf,njplev)  ! transmittance from each 
                                                !   standard pressure level
  Real(Kind=jprb) , INTENT(out)    :: tausfc(knchpf)      ! transmittance from surface

  Real(Kind=jprb) , INTENT(out)    :: tau_d(knchpf,njplev)  ! transmittance from each 
                                                !   standard pressure level
  Real(Kind=jprb) , INTENT(out)    :: tausfc_d(knchpf)      ! transmittance from surface

  Integer(Kind=jpim), INTENT(IN)   :: nbtout
  Integer(Kind=jpim), INTENT(IN)   :: nchannels         ! Number of internal radiances
  Integer(Kind=jpim), INTENT(IN)   :: nfrequencies      ! Number of output frequencies

! Local arrays:

  Type( rttov_coef ), pointer :: coef_pointer         ! coefficients 
  Type(profile_type)   :: profiles(knpf)
  Type(profile_type)   :: profiles_ad(knpf)
  Type(radiance_type)  :: radiance
  Type(radiance_type)  :: radiance_ad
  Type(transmission_type)  :: transmission
  Type(transmission_type)  :: transmission_ad
  
  Logical :: calcemiss  (nchannels)

  Integer(Kind=jpim)  :: errorstatus(knpf)
  Integer(Kind=jpim)  :: i,ibtout,jch,nch,j,jpol,ilev

  Integer(Kind=jpim) :: polarisations (nchannels, 3)
  Integer(Kind=jpim) :: channels      (nfrequencies)
  Integer(Kind=jpim) :: lprofiles     (nfrequencies)

  Real(Kind=jprb)    :: pol_id

  Real(Kind=jprb) :: emissivity       (nchannels)
  Real(Kind=jprb) :: emissivity_ad    (nchannels)
  ! DEBUG change nchannels to nfrequencies
  Real(Kind=jprb) :: input_emissivity (nfrequencies)

  Character (len=7)               :: NameOfRoutine = 'rttovad'
  Logical   :: switchrad  ! true if input is BT

  Real(Kind=jprb), target :: p__p   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__t   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__q   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__o3  (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__co2 (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p__clw (coef(ksat)%nlevels,knpf)

  Real(Kind=jprb), target :: p_ad__p   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p_ad__t   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p_ad__q   (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p_ad__o3  (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p_ad__co2 (coef(ksat)%nlevels,knpf)
  Real(Kind=jprb), target :: p_ad__clw (coef(ksat)%nlevels,knpf)

  Real(Kind=jprb), target :: t__tau_surf         (nchannels)
  Real(Kind=jprb), target :: t__tau_layer        (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: t__od_singlelayer   (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: t_ad__tau_surf      (nchannels)
  Real(Kind=jprb), target :: t_ad__tau_layer     (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: t_ad__od_singlelayer(coef(ksat)%nlevels, nchannels)

  Real(Kind=jprb), target :: r__overcast         (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: r__downcld          (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: r__clear_out        (nbtout      )
  Real(Kind=jprb), target :: r__out              (nbtout      )
  Real(Kind=jprb), target :: r__out_clear        (nbtout      )
  Real(Kind=jprb), target :: r__total_out        (nbtout      )
  Real(Kind=jprb), target :: r__clear            (nchannels)
  Real(Kind=jprb), target :: r__cloudy           (nchannels)
  Real(Kind=jprb), target :: r__total            (nchannels)
  Real(Kind=jprb), target :: r__bt               (nchannels)
  Real(Kind=jprb), target :: r__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r__upclear          (nchannels)
  Real(Kind=jprb), target :: r__dnclear          (nchannels)
  Real(Kind=jprb), target :: r__reflclear        (nchannels)

  Real(Kind=jprb), target :: r_ad__overcast         (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: r_ad__downcld          (coef(ksat)%nlevels, nchannels)
  Real(Kind=jprb), target :: r_ad__clear_out        (nbtout      )
  Real(Kind=jprb), target :: r_ad__out              (nbtout      )
  Real(Kind=jprb), target :: r_ad__out_clear        (nbtout      )
  Real(Kind=jprb), target :: r_ad__total_out        (nbtout      )
  Real(Kind=jprb), target :: r_ad__clear            (nchannels)
  Real(Kind=jprb), target :: r_ad__cloudy           (nchannels)
  Real(Kind=jprb), target :: r_ad__total            (nchannels)
  Real(Kind=jprb), target :: r_ad__bt               (nchannels)
  Real(Kind=jprb), target :: r_ad__bt_clear         (nchannels)
  Real(Kind=jprb), target :: r_ad__upclear          (nchannels)
  Real(Kind=jprb), target :: r_ad__dnclear          (nchannels)
  Real(Kind=jprb), target :: r_ad__reflclear        (nchannels)

  REAL(KIND=JPRB) :: ZHOOK_HANDLE

!- End of header ------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOVAD',0,ZHOOK_HANDLE)

  pav(:,:,:) = 0.0_JPRB
  psav(:,:)  = 0.0_JPRB
  pssv(:,:)  = 0.0_JPRB
  pcv(:,:)   = 0.0_JPRB
  pemis(:)   = 0.0_JPRB
  prad(:)    = 0.0_JPRB
  radov(:,:) = 0.0_JPRB
  rado(:)    = 0.0_JPRB
  tau(:,:)   = 0.0_JPRB
  tausfc(:)  = 0.0_JPRB

  switchrad = .true.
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
  ! Memory allocation for RTTOV_AD
  !-------------------------------

  Do j = 1, knpf
     ! allocate model profiles atmospheric arrays with model levels dimension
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

  ! DEBUG extract this case from previous loop
  if(coef(ksat) % nco2 > 0) then
     Do j = 1, knpf
       profiles(j) % co2 => p__co2(:,j)
       profiles_ad(j) % co2 => p_ad__co2(:,j)
     End Do
  endif

  Do j = 1, knpf

     profiles(j) % nlevels =  coef(ksat) % nlevels 
     profiles_ad(j) % nlevels =  coef(ksat) % nlevels

     profiles(j) % p    (:) = ppres(:)
     profiles(j) % t    (:) = pav_d(:,1,j)
     profiles(j) % q    (:) = pav_d(:,2,j) * q_mixratio_to_ppmv
     profiles(j) % o3   (:) = pav_d(:,3,j) * o3_mixratio_to_ppmv
     profiles(j) % clw  (:) = pav_d(:,4,j)
     if(coef(ksat) % nco2 > 0) then
       if(njpnav < 5) then
         profiles(j) % co2  (:) = 377.0_JPRB
       else
         profiles(j) % co2  (:) = pav_d(:,5,j) * co2_mixratio_to_ppmv
       endif
     endif
     profiles(j) % ozone_data = .true.
     if(coef(ksat) % nco2 > 0) then
       profiles(j) % co2_data   = .true.
     else
       profiles(j) % co2_data   = .false.
     endif
     profiles(j) % clw_data   = profiles(j) % clw(1) > 0.0_JPRB
     profiles(j) % s2m % t = psav_d(1,j)
     profiles(j) % s2m % q = psav_d(2,j) * q_mixratio_to_ppmv
     profiles(j) % s2m % p = psav_d(3,j)
     profiles(j) % s2m % u = psav_d(4,j)
     profiles(j) % s2m % v = psav_d(5,j)
     profiles(j) % skin % t       = pssv_d(1,j)
!       profiles(j) % skin % fastem  = pssv_d(2:6,j)
     profiles(j) % skin % fastem(1)  = 0.0_JPRB
     profiles(j) % skin % fastem(2)  = 0.0_JPRB
     profiles(j) % skin % fastem(3)  = 0.0_JPRB
     profiles(j) % skin % fastem(4)  = 0.0_JPRB
     profiles(j) % skin % fastem(5)  = 0.0_JPRB
     profiles(j) % skin % surftype= ksurf(j)
     profiles(j) % ctp            = pcv_d(1,j)
     profiles(j) % cfraction      = pcv_d(2,j)
     profiles(j) % zenangle       = pangl(j)
     profiles(j) % azangle        =  0.0_JPRB


     profiles_ad(j) % p    (:) = 0.0_JPRB
     profiles_ad(j) % t    (:) = 0.0_JPRB
     profiles_ad(j) % q    (:) = 0.0_JPRB
     profiles_ad(j) % o3   (:) = 0.0_JPRB
     profiles_ad(j) % clw  (:) = 0.0_JPRB
     if(coef(ksat) % nco2 > 0) then
       profiles_ad(j) % co2  (:) = 0.0_JPRB
     endif
     profiles_ad(j) % ozone_data = .true.
     if(coef(ksat) % nco2 > 0) then
       profiles_ad(j) % co2_data   = .true.
     else
       profiles_ad(j) % co2_data   = .false.
     endif
     profiles_ad(j) % clw_data   = profiles(j) % clw(1) > 0.0_JPRB
     profiles_ad(j) % s2m % t = 0.0_JPRB
     profiles_ad(j) % s2m % q = 0.0_JPRB
     profiles_ad(j) % s2m % p = 0.0_JPRB
     profiles_ad(j) % s2m % u = 0.0_JPRB
     profiles_ad(j) % s2m % v = 0.0_JPRB
     profiles_ad(j) % skin % t       = 0.0_JPRB
     profiles_ad(j) % skin % fastem  = 0.0_JPRB
     profiles_ad(j) % skin % surftype= ksurf(j)
     profiles_ad(j) % ctp            = 0.0_JPRB
     profiles_ad(j) % cfraction      = 0.0_JPRB
     profiles_ad(j) % zenangle       = 0.0_JPRB
     profiles_ad(j) % azangle        = 0.0_JPRB

  End Do

  transmission % tau_surf          => t__tau_surf
  transmission % tau_layer         => t__tau_layer
  transmission % od_singlelayer    => t__od_singlelayer
  transmission_ad % tau_surf       => t_ad__tau_surf
  transmission_ad% tau_layer       => t_ad__tau_layer
  transmission_ad % od_singlelayer => t_ad__od_singlelayer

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

  radiance_ad % overcast    => r_ad__overcast
  radiance_ad % downcld     => r_ad__downcld
  radiance_ad % clear_out   => r_ad__clear_out
  radiance_ad % out         => r_ad__out
  radiance_ad % out_clear   => r_ad__out_clear
  radiance_ad % total_out   => r_ad__total_out
  radiance_ad % clear       => r_ad__clear
  radiance_ad % cloudy      => r_ad__cloudy
  radiance_ad % total       => r_ad__total
  radiance_ad % bt          => r_ad__bt
  radiance_ad % bt_clear    => r_ad__bt_clear
  radiance_ad % upclear     => r_ad__upclear
  radiance_ad % dnclear     => r_ad__dnclear
  radiance_ad % reflclear   => r_ad__reflclear

  ! Build the list of channels/profiles indices
  input_emissivity(:) = pemis_d(:)
  Call rttov_setupindex_ec (nfrequencies, kchan, nchannels, coef(ksat ),  &
   & input_emissivity,polarisations,emissivity)

  !
  ! initialise downwelling radiance in case of 
  ! "not cloudy" calculation condition
  radiance % downcld(:,:) = 0._JPRB

  radiance_ad % overcast (:,:) =  0._JPRB
  radiance_ad % downcld  (:,:) =  0._JPRB

  radiance_ad % clear_out(:) = 0._JPRB
  radiance_ad % out(:) = 0._JPRB
  radiance_ad % out_clear(:) = 0._JPRB
  radiance_ad % total_out(:) = 0._JPRB
  
  radiance_ad % clear(:) = 0._JPRB
  radiance_ad % cloudy(:) = 0._JPRB
  radiance_ad % total(:) = 0._JPRB
  radiance_ad % bt(:) = 0._JPRB
  radiance_ad % bt_clear(:) = 0._JPRB
  radiance_ad % upclear  (:) =  0._JPRB
  radiance_ad % dnclear  (:) =  0._JPRB
  radiance_ad % reflclear(:) =  0._JPRB
  
  transmission_ad % tau_surf(:) =  0._JPRB
  transmission_ad % tau_layer(:,:) =  0._JPRB
  transmission_ad % od_singlelayer(:,:) = 0.0_JPRB
  
  radiance_ad % out(:) = ptb(:)

  If( coef(ksat) % id_sensor == sensor_id_mw) then
    Do j = 1, nchannels
       jpol = polarisations(j,2)
       radiance_ad % total(j) = prad(jpol)
       radiance_ad % cloudy(j) = rado(jpol)
       transmission_ad % tau_surf(j) = tausfc(jpol)
       radiance_ad % reflclear(j) = radov(jpol,2*njplev+2)
       radiance_ad % upclear  (j) = radov(jpol,2*njplev+1)

      Do ilev = 1 , njplev
       radiance_ad % overcast (ilev,j) = radov(jpol,ilev    )
       radiance_ad % downcld  (ilev,j) = radov(jpol,njplev+ilev      )
       transmission_ad % tau_layer(ilev,j) = tau(jpol,ilev)
      End Do
    End Do
  Else
    Do j = 1, nfrequencies
       radiance_ad % total(j) = prad(j)
       radiance_ad % cloudy(j) = rado(j)
       transmission_ad % tau_surf(j) = tausfc(j)
       radiance_ad % reflclear(j) = radov(j,2*njplev+2)
       radiance_ad % upclear  (j) = radov(j,2*njplev+1)

      Do ilev = 1 , njplev
       radiance_ad % overcast (ilev,j) = radov(j,ilev    )
       radiance_ad % downcld  (ilev,j) = radov(j,njplev+ilev      )
       transmission_ad % tau_layer(ilev,j) = tau(j,ilev)
      End Do
    End Do
  Endif

  emissivity_ad(:) = 0.0_JPRB
  Do j = 1,nchannels
     calcemiss(j) = .false.
     if( emissivity(j)  > 1.5_JPRB ) calcemiss(j) = .true.
     if( emissivity(j)  < .01_JPRB ) calcemiss(j) = .true.
  End Do

  Call rttov_ad( &
   & errorstatus,     &! out
   & nfrequencies,    &! in
   & nchannels,       &! in
   & nbtout,          &! in
   & knpf,            &! in
   & kchan,           &! in
   & polarisations,   &! in
   & kprof,           &! in
   & profiles,        &! in
   & coef_pointer,    &! in
   & lcloud,          &! in
   & switchrad,       &! in
   & calcemiss,       &! in
   & emissivity,      &! inout
   & profiles_ad,     &! in
   & emissivity_ad,   &! inout
   & transmission,    &! inout
   & transmission_ad, &! inout
   & radiance,        &! inout
   & radiance_ad  )    ! inout 

  Do j = 1, knpf
     If( errorstatus(j) == errorstatus_fatal ) then
        ifail(j,:) = 20 ! unphysical profile 
     Else If( errorstatus(j) == errorstatus_warning ) then
        ifail(j,:) = 11 ! outside profile limits 
     Else
        ifail(j,:) = 0
     End If
  End Do

  Do j = 1, nchannels
     jpol = polarisations(j,2)
     
     prad_d(jpol)  = radiance % total(j)
     ptb_d(jpol)   = radiance % bt(j)
     rado_d(jpol)  = radiance % cloudy(j)
     tausfc_d(jpol) = transmission % tau_surf(j)
     
     radov_d(jpol,2*njplev+2)         = radiance % reflclear(j)
     radov_d(jpol,2*njplev+1)         = radiance % upclear  (j)

     Do ilev = 1 , njplev
        radov_d(jpol,ilev    )           = radiance % overcast (ilev,j)
        radov_d(jpol,njplev+ilev      )  = radiance % downcld  (ilev,j)
        tau_d(jpol,ilev)                 = transmission % tau_layer(ilev,j)
     End Do
  End Do

  Do j = 1, knpf
     pav(:,1,j)=pav(:,1,j)+profiles_ad(j) % t    (:) 
     pav(:,2,j)=pav(:,2,j)+profiles_ad(j) % q    (:)*q_mixratio_to_ppmv 
     pav(:,3,j)=pav(:,3,j)+profiles_ad(j) % o3   (:)*o3_mixratio_to_ppmv
     pav(:,4,j)=pav(:,4,j)+profiles_ad(j) % clw  (:)
     if(coef(ksat) % nco2 > 0) then
       if(njpnav < 5) then
         !do nothing
       else
         pav(:,5,j)=pav(:,5,j)+profiles_ad(j) % co2  (:)*co2_mixratio_to_ppmv
       endif
     endif
     if(coef(ksat) % nco2 <= 0 .and. njpnav == 5) pav(:,5,j)=pav(:,5,j)
     psav(1,j)=psav(1,j)+profiles_ad(j) % s2m % t 
     psav(2,j)=psav(2,j)+profiles_ad(j) % s2m % q*q_mixratio_to_ppmv
     psav(3,j)=psav(3,j)+profiles_ad(j) % s2m % p 
     psav(4,j)=psav(4,j)+profiles_ad(j) % s2m % u 
     psav(5,j)=psav(5,j)+profiles_ad(j) % s2m % v 
     pssv(1,j)=pssv(1,j)+profiles_ad(j) % skin % t
     pssv(2:6,j)=pssv(2:6,j)+profiles_ad(j) % skin % fastem  
     pcv(1,j)=pcv(1,j)+profiles_ad(j) % ctp 
     pcv(2,j)=pcv(2,j)+profiles_ad(j) % cfraction
  End Do

  IF (LHOOK) CALL DR_HOOK('RTTOVAD',1,ZHOOK_HANDLE)

END SUBROUTINE RTTOVAD
