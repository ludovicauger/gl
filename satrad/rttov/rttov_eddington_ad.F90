!
Subroutine rttov_eddington_ad ( &
     & nfrequencies,      &! in
     & nchannels,         &! in
     & nprofiles,         &! in
     & lprofiles,         &! in
     & angles,            &! in
     & profiles,          &! in
     & profiles_ad,       &! inout
     & cld_profiles,      &! in
     & coef,              &! in
     & scatt_aux,         &! in
     & scatt_aux_ad,      &! inout
     & cld_radiance,      &! inout
     & cld_radiance_ad)    ! inout 


  ! Description:
  ! AD of routine 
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
  !  1.3       03/2004   Polarimetry added (R Saunders)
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
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)      ! Profiles indices
  Type(geometry_Type),      Intent(in)    :: angles(nprofiles)            ! angles
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)          ! Profiles on RTTOV levels
  Type(profile_Type),       Intent(inout) :: profiles_ad(nprofiles)          ! Profiles on RTTOV levels
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles)      ! Cloud profiles on NWP levels
  Type(rttov_scatt_coef),   Intent(in)    :: coef                         ! RTTOV_SCATT Coefficients
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux                    ! auxiliary profile variables for RTTOV_SCATT
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux_ad                 ! auxiliary profile variables for RTTOV_SCATT
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance                 ! radiances
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance_ad              ! radiances

  !local variables
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dp           !D+ for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dm           !D- for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_up         !Upward source terms
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_do         !Downward source terms
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dp_ad           !D+ for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dm_ad           !D- for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_up_ad         !Upward source terms
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_do_ad         !Downward source terms
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: bt_sto


  Real(Kind=jprb), Dimension (nchannels, 0:cld_profiles(1)%nlevels ) :: irad_do1     !Downward radiance above cloud top
  Real(Kind=jprb), Dimension (nchannels, 0:cld_profiles(1)%nlevels ) :: irad_do2     !Downward radiance above cloud top
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_sfc     !Inward radiances at surface
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_space   !Downward radiances from space
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1)%nlevels+1 ) :: tau_t        !Optical depths integreated over all levels
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_do_ad      !Downward radiance above cloud top
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_sfc_ad     !Inward radiances at surface
  Real(Kind=jprb), Dimension (nchannels)                             :: tau_t_ad        !Optical depths integreated over all levels

  Integer(Kind=jpim)  :: ilayer, jlayer, ipf,  j, nwp_levels 
  REAL(KIND=JPRB) :: ZHOOK_HANDLE



  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EDDINGTON_AD',0,ZHOOK_HANDLE)
  nwp_levels = cld_profiles(1) % nlevels                 

  !# Inward radiances at boundaries
  Do j = 1, nfrequencies
     ipf = lprofiles(j)
     irad_sfc(j) = scatt_aux % ems_cld(j) * profiles(ipf) % skin % t
  End do
  irad_space(1:nchannels) = tcosmic
  cld_radiance % bt(1:nchannels) = 0.0_JPRB

  Do j = 1, nfrequencies
     ipf = lprofiles(j)
     !# Source terms w/o scattering, B = linear w.r.t. depth. B(t) = B(t0)
     j_up(j,:) = scatt_aux % b0(ipf,:) * (1.0_JPRB - scatt_aux % tau(j,:)) 
     j_do(j,:) = j_up(j,:)
  Enddo

  !# Downward radiance above cloud top
  irad_do1(1:nchannels,0) = irad_space(1:nchannels)
  Do j = 1, nchannels
     Do ilayer = 1, scatt_aux % mclayer(j)-1
     irad_do1(j,ilayer) = irad_do1(j,ilayer-1)*scatt_aux % tau(j,ilayer)+j_do(j,ilayer)
     End do
     irad_do1(j,nwp_levels) = irad_do1(j,scatt_aux % mclayer(j)-1)
  End do

  !# Get D+, D- from bounday conditions
  If (maxval(scatt_aux % mclayer) > 0) Then

     Call rttov_boundaryconditions (&
      & nwp_levels,    &! in
      & nprofiles,     &! in
      & nfrequencies,  &! in
      & nchannels,     &! in
      & lprofiles,     &! in
      & scatt_aux,     &! in
      & profiles ,     &! in
      & irad_do1(:,nwp_levels),          &! in
      & dp,            &! out
      & dm)             ! out 

     !# Integrate source terms
     Call rttov_integratesource (&
      & nwp_levels,    &! in
      & nprofiles,     &! in
      & nchannels,     &! in
      & nfrequencies,  &! in
      & lprofiles,     &! in
      & angles,        &! in
      & scatt_aux,     &! in
      & dp,            &! in
      & dm,            &! in
      & j_do,          &! inout
      & j_up)           ! inout 

  Endif

  !# Integrate radiances
  irad_do2(1:nchannels,0) = irad_space(1:nchannels)
  Do ilayer = 1, nwp_levels
     irad_do2(:,ilayer) = irad_do2(:,ilayer-1) * scatt_aux % tau(:,ilayer) + j_do(:,ilayer)
  Enddo

  !# Calculate upwelling radiances at the top of each layer
  tau_t(:,nwp_levels+1) = 1._JPRB
  Do  jlayer = nwp_levels, 1, -1
     tau_t(:,jlayer) = tau_t(:,jlayer+1) * scatt_aux % tau(:,jlayer)
     bt_sto(:,jlayer) = cld_radiance % bt(:)
     cld_radiance % bt(:)  = cld_radiance % bt(:) * scatt_aux % tau(:,jlayer) + j_up(:,jlayer)
  Enddo
  cld_radiance % bt(:) = cld_radiance % bt(:) + (irad_sfc(:)+scatt_aux % ref_cld(:) *  &
  & irad_do2(:,nwp_levels)) * tau_t(:,1) 

  !#
  !# Start of AD computations
  !#

  dp_ad = 0._JPRB
  dm_ad = 0._JPRB

  !# Calculate upwelling radiances at the top of each layer
  irad_sfc_ad(:) = tau_t(:,1) * cld_radiance_ad % out(:)
  tau_t_ad(:) = (irad_sfc(:) + scatt_aux % ref_cld(:) * irad_do2(:,nwp_levels)) * cld_radiance_ad % out(:)
  irad_do_ad(:) = scatt_aux % ref_cld(:) * tau_t(:,1) * cld_radiance_ad % out(:)
  scatt_aux_ad % ref_cld(:) = scatt_aux_ad % ref_cld(:) + irad_do2(:,nwp_levels) * tau_t(:,1) * cld_radiance_ad % out(:)
  Do  jlayer = 1, nwp_levels
     j_up_ad(:,jlayer) = cld_radiance_ad % out(:)
     scatt_aux_ad % tau(:,jlayer) = scatt_aux_ad % tau(:,jlayer) + bt_sto(:,jlayer) * cld_radiance_ad % out(:)
     cld_radiance_ad % out(:) = scatt_aux % tau(:,jlayer) * cld_radiance_ad % out(:)
     scatt_aux_ad % tau(:,jlayer) = scatt_aux_ad % tau(:,jlayer) + tau_t_ad(:) * tau_t(:,jlayer+1)
     tau_t_ad(:) = tau_t_ad(:) * scatt_aux % tau(:,jlayer)
  Enddo
  tau_t_ad(:) = 0._JPRB

  !# Integrate radiances
  Do ilayer = nwp_levels, 1, -1
     j_do_ad(:,ilayer) = irad_do_ad(:)
     scatt_aux_ad % tau(:,ilayer) = scatt_aux_ad % tau(:,ilayer) + irad_do2(:,ilayer-1) * irad_do_ad(:)
     irad_do_ad(:) = irad_do_ad(:) * scatt_aux % tau(:,ilayer)
  Enddo
  irad_do_ad(1:nchannels) = 0._JPRB

  !# Get D+, D- from bounday conditions
  If (maxval(scatt_aux % mclayer) > 0) Then

     !# Integrate source terms
     Call rttov_integratesource_ad (&
      & nwp_levels,    &! in
      & nprofiles,     &! in
      & nfrequencies,  &! in
      & nchannels,     &! in
      & lprofiles,     &! in
      & angles,        &! in
      & scatt_aux,     &! in
      & scatt_aux_ad,     &! in
      & dp,            &! in
      & dp_ad,         &! in
      & dm,           &! in
      & dm_ad,       &! in
      & j_do,          &! inout
      & j_do_ad,       &! inout
      & j_up,          &! inout
      & j_up_ad)        ! inout 

     Call rttov_boundaryconditions_ad (&
      & nwp_levels,    &! in
      & nprofiles,     &! in
      & nfrequencies,  &! in
      & nchannels,     &! in
      & lprofiles,     &! in
      & scatt_aux,        &! in
      & scatt_aux_ad,     &! in
      & profiles,         &! in
      & profiles_ad ,     &! in
      & irad_do1(:,nwp_levels),          &! in
      & irad_do_ad,       &! in
      & dp,               &! out
      & dp_ad,            &! out
      & dm,               &! out
      & dm_ad)           ! out 

  Endif

  !# Downward radiance above cloud top
  Do j = 1, nchannels
     Do ilayer = scatt_aux % mclayer(j)-1, 1, -1
        j_do_ad(j,ilayer) = j_do_ad(j,ilayer) + irad_do_ad(j)
        scatt_aux_ad % tau(j,ilayer) = scatt_aux_ad % tau(j,ilayer) + irad_do1(j,ilayer-1) * irad_do_ad(j)
        irad_do_ad(j) = irad_do_ad(j) * scatt_aux % tau(j,ilayer)
     End do
  End do
  irad_do_ad(1:nchannels) = 0._JPRB

  !# Inward radiances at boundaries
  Do j = nfrequencies, 1, -1
     ipf = lprofiles(j)
     !# Source terms w/o scattering, B = linear w.r.t. depth. B(t) = B(t0)
     j_up_ad(j,:) = j_up_ad(j,:) + j_do_ad(j,:) 
     j_do_ad(j,:) = 0._JPRB
     scatt_aux_ad % tau(j,:)  = scatt_aux_ad % tau(j,:)  - scatt_aux % b0(ipf,:)        * j_up_ad(j,:)
     scatt_aux_ad % b0(ipf,:) = scatt_aux_ad % b0(ipf,:) + (1.0_JPRB - scatt_aux % tau(j,:)) * j_up_ad(j,:)
     j_up_ad(j,:) = 0._JPRB
  Enddo

  Do j = 1, nfrequencies
     ipf = lprofiles(j)
     scatt_aux_ad % ems_cld(j) = scatt_aux_ad % ems_cld(j) + profiles(ipf) % skin % t * irad_sfc_ad(j)
     profiles_ad(ipf) % skin % t = profiles_ad(ipf) % skin % t + scatt_aux % ems_cld(j) * irad_sfc_ad(j)
     irad_sfc_ad(j) = 0._JPRB
  End do
  irad_space(1:nchannels) = 0._JPRB
  cld_radiance_ad % out(1:nchannels) = 0.0_JPRB
  IF (LHOOK) CALL DR_HOOK('RTTOV_EDDINGTON_AD',1,ZHOOK_HANDLE)

End Subroutine rttov_eddington_ad
