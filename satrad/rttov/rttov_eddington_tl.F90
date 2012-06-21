!
Subroutine rttov_eddington_tl ( &
     & nfrequencies,      &! in
     & nchannels,         &! in
     & nprofiles,         &! in
     & lprofiles,         &! in
     & angles,            &! in
     & profiles,          &! in
     & profiles_tl,       &! in
     & cld_profiles,      &! in
     & coef,              &! in
     & scatt_aux,         &! in
     & scatt_aux_tl,      &! in
     & cld_radiance,      &! inout
     & cld_radiance_tl)    ! inout 


  ! Description:
  ! to compute Eddington approximation to RT
  !
  ! Copyright:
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
  ! Method:
  ! - Chevallier, F., and P. Bauer, 2003:
  !     Model rain and clouds over oceans: comparison with SSM/I observations.
  !     Mon. Wea. Rev., 131, 1240-1255.
  ! - Moreau, E., P. Bauer and F. Chevallier, 2002: Microwave radiative transfer modeling in clouds and precipitation.
  !     Part II: Model evaluation.
  !     NWP SAF Report No. NWPSAF-EC-TR-006, 27 pp.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       09/2002   Initial version (E. Moreau)
  !  1.1       05/2003   RTTOV7.3 compatible (F. Chevallier)
  !  1.2       07/2003   E. Moreau
  !  1.3       03/2004   R.Saunders
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_types, Only :    &
       & rttov_scatt_coef     ,&
       & geometry_Type        ,&
       & profile_Type         ,&
       & profile_cloud_Type   ,&
       & profile_scatt_aux    ,&
       & radiance_cloud_Type 
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Parameters:
  Use rttov_const, Only: &
       & tcosmic 

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles                    ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies                 ! Number of channels
  Integer(Kind=jpim),                  Intent(in)    :: nchannels                    ! Number of radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)     ! Profiles indices
  Type(geometry_Type),      Intent(in)    :: angles(nprofiles)            ! angles
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)          ! Profiles on RTTOV levels
  Type(profile_Type),       Intent(in)    :: profiles_tl(nprofiles)          ! Profiles on RTTOV levels
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles)      ! Cloud profiles on NWP levels
  Type(rttov_scatt_coef),   Intent(in)    :: coef                         ! RTTOV_SCATT Coefficients
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux                    ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux_tl                 ! auxiliary profile variables for RTTOV_SCATT
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance                 ! radiances
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance_tl              ! radiances

  !local variables
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dp           !D+ for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dm           !D- for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_up         !Upward source terms
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_do         !Downward source terms
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dp_tl           !D+ for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dm_tl           !D- for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_up_tl         !Upward source terms
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_do_tl         !Downward source terms


  Real(Kind=jprb), Dimension (nchannels)                             :: irad_do      !Downward radiance above cloud top
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_sfc     !Inward radiances at surface
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_space   !Downward radiances from space
  Real(Kind=jprb), Dimension (nchannels)                             :: tau_t        !Optical depths integreated over all levels
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_do_tl      !Downward radiance above cloud top
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_sfc_tl     !Inward radiances at surface
  Real(Kind=jprb), Dimension (nchannels)                             :: tau_t_tl        !Optical depths integreated over all levels

  Integer(Kind=jpim)  :: ilayer, jlayer, ipf,  j, nwp_levels 
  REAL(KIND=JPRB) :: ZHOOK_HANDLE



  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EDDINGTON_TL',0,ZHOOK_HANDLE)
  nwp_levels = cld_profiles(1) % nlevels                 

  !# Inward radiances at boundaries
  Do j = 1, nfrequencies
     ipf = lprofiles(j)
     irad_sfc_tl(j) = scatt_aux_tl % ems_cld(j) * profiles(ipf) % skin % t + scatt_aux % ems_cld(j) * profiles_tl(ipf) % skin % t
     irad_sfc(j) = scatt_aux % ems_cld(j) * profiles(ipf) % skin % t
  End do
  irad_space(1:nchannels) = tcosmic
  cld_radiance_tl % bt(1:nchannels) = 0.0_JPRB
  cld_radiance % bt(1:nchannels) = 0.0_JPRB

  Do j = 1, nfrequencies
     ipf = lprofiles(j)
     !# Source terms w/o scattering, B = linear w.r.t. depth. B(t) = B(t0)
     j_up_tl(j,:) = scatt_aux_tl % b0(ipf,:) * (1.0_JPRB - scatt_aux % tau(j,:)) - scatt_aux % b0(ipf,:) * scatt_aux_tl % tau(j,:)
     j_up(j,:) = scatt_aux % b0(ipf,:) * (1.0_JPRB - scatt_aux % tau(j,:)) 
     j_do_tl(j,:) = j_up_tl(j,:)
     j_do(j,:) = j_up(j,:)
  Enddo

  !# Downward radiance above cloud top
  irad_do_tl(1:nchannels) = 0._JPRB
  irad_do(1:nchannels) = irad_space(1:nchannels)
  Do j = 1, nchannels
     Do ilayer = 1, scatt_aux % mclayer(j)-1
        irad_do_tl(j) = irad_do_tl(j) * scatt_aux % tau(j,ilayer) + irad_do(j) * scatt_aux_tl % tau(j,ilayer) + j_do_tl(j,ilayer)
        irad_do(j) = irad_do(j) * scatt_aux % tau(j,ilayer) + j_do(j,ilayer)
     End do
  End do

  !# Get D+, D- from bounday conditions
  If (maxval(scatt_aux % mclayer) > 0) Then

     Call rttov_boundaryconditions_tl (&
      & nwp_levels,    &! in
      & nprofiles,     &! in
      & nfrequencies,  &! in
      & nchannels,     &! in
      & lprofiles,     &! in
      & scatt_aux,        &! in
      & scatt_aux_tl,     &! in
      & profiles,         &! in
      & profiles_tl ,     &! in
      & irad_do,          &! in
      & irad_do_tl,       &! in
      & dp,               &! out
      & dp_tl,            &! out
      & dm,               &! out
      & dm_tl)           ! out 


     !# Integrate source terms
     Call rttov_integratesource_tl (&
      & nwp_levels,    &! in
      & nprofiles,     &! in
      & nfrequencies,  &! in
      & nchannels,     &! in
      & lprofiles,     &! in
      & angles,        &! in
      & scatt_aux,     &! in
      & scatt_aux_tl,  &! in
      & dp,            &! in
      & dp_tl,         &! in
      & dm,            &! in
      & dm_tl,         &! in
      & j_do,          &! inout
      & j_do_tl,       &! inout
      & j_up,          &! inout
      & j_up_tl)        ! inout 

  Endif

  !# Integrate radiances
  irad_do_tl(1:nchannels) = 0._JPRB
  irad_do(1:nchannels) = irad_space(1:nchannels)
  Do ilayer = 1, nwp_levels
     irad_do_tl(:) = irad_do_tl(:) * scatt_aux % tau(:,ilayer) + irad_do(:) * scatt_aux_tl % tau(:,ilayer) + j_do_tl(:,ilayer)
     irad_do(:) = irad_do(:) * scatt_aux % tau(:,ilayer) + j_do(:,ilayer)
  Enddo

  !# Calculate upwelling radiances at the top of each layer
  tau_t_tl(:) = 0._JPRB
  tau_t(:) = 1._JPRB
  Do  jlayer = nwp_levels, 1, -1
     tau_t_tl(:) = tau_t_tl(:) * scatt_aux % tau(:,jlayer) + tau_t(:) * scatt_aux_tl % tau(:,jlayer)
     tau_t(:) = tau_t(:) * scatt_aux % tau(:,jlayer)
     cld_radiance_tl % bt(:)  = cld_radiance_tl % bt(:) * scatt_aux % tau(:,jlayer) + &
     & cld_radiance % bt(:) * scatt_aux_tl % tau(:,jlayer) + j_up_tl(:,jlayer) 
     cld_radiance % bt(:)  = cld_radiance % bt(:) * scatt_aux % tau(:,jlayer) + j_up(:,jlayer)
  Enddo
  cld_radiance_tl % bt(:) = cld_radiance_tl % bt(:) &
      & + (irad_sfc_tl(:) + scatt_aux_tl % ref_cld(:) * irad_do(:) + scatt_aux % ref_cld(:) * irad_do_tl(:)) * tau_t(:) &
      & + (irad_sfc(:) + scatt_aux % ref_cld(:) * irad_do(:)) * tau_t_tl(:) 
  cld_radiance % bt(:) = cld_radiance % bt(:) + (irad_sfc(:) + scatt_aux % ref_cld(:) * irad_do(:)) * tau_t(:)
  IF (LHOOK) CALL DR_HOOK('RTTOV_EDDINGTON_TL',1,ZHOOK_HANDLE)

End Subroutine rttov_eddington_tl
