!
Subroutine rttov_eddington ( &
     & nfrequencies,      &! in
     & nchannels,         &! in
     & nprofiles,         &! in
     & lprofiles,         &! in
     & angles,            &! in
     & profiles,          &! in
     & cld_profiles,      &! in
     & coef,              &! in
     & scatt_aux,         &! in
     & cld_radiance)       ! inout 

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
  !  1.0       09/2002   Initial version (P. Bauer, E. Moreau)
  !  1.1       05/2003   RTTOV7.3 compatible (F. Chevallier)
  !  1.2       07/2003   E. Moreau
  !  1.3       03/2004   Added polarimetry options ( R Saunders)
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
  Integer(Kind=jpim),                  Intent(in)    :: nchannels                    ! Number of  radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)      ! Profiles indices
  Type(geometry_Type),      Intent(in)    :: angles(nprofiles)            ! angles
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)          ! Profiles on RTTOV levels
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles)      ! Cloud profiles on NWP levels
  Type(rttov_scatt_coef),   Intent(in)    :: coef                         ! RTTOV_SCATT Coefficients
  Type(profile_scatt_aux),  Intent(in)    :: scatt_aux                    ! auxiliary profile variables for RTTOV_SCATT
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance                 ! radiances

  !local variables
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dp           !D+ for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: dm           !D- for boundary conditions
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_up         !Upward source terms
  Real(Kind=jprb), Dimension (nchannels, cld_profiles(1) % nlevels ) :: j_do         !Downward source terms
! Real, Dimension (nchannels, cld_profiles(1) % nlevels ) :: irad_up_tmp  !Upward radiances at each levels
! Real, Dimension (nchannels, cld_profiles(1) % nlevels ) :: irad_do_tmp  !Downward radiances at each levels

  Real(Kind=jprb), Dimension (nchannels)                             :: irad_do      !Downward radiance above cloud top
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_sfc     !Inward radiances at surface
  Real(Kind=jprb), Dimension (nchannels)                             :: irad_space   !Downward radiances from space
  Real(Kind=jprb), Dimension (nchannels)                             :: tau_t        !Optical depths integreated over all levels

  Integer(Kind=jpim)  :: ilayer, jlayer, ipf, j, nwp_levels 
  REAL(KIND=JPRB) :: ZHOOK_HANDLE



  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_EDDINGTON',0,ZHOOK_HANDLE)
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
     j_do(j,:) = scatt_aux % b0(ipf,:) * (1.0_JPRB - scatt_aux % tau(j,:)) 
  Enddo

  !# Downward radiance above cloud top
  irad_do(1:nchannels) = irad_space(1:nchannels)
  Do j = 1, nchannels
     Do ilayer = 1, scatt_aux % mclayer(j)-1
        irad_do(j) = irad_do(j) * scatt_aux % tau(j,ilayer) + j_do(j,ilayer)
     End do
  End do

  !# Get D+, D- from bounday conditions
  If (maxval(scatt_aux % mclayer) > 0) Then

     Call rttov_boundaryconditions (&
&     nwp_levels,    &! in
&     nprofiles,     &! in
&     nfrequencies,  &! in
&     nchannels,     &! in
&     lprofiles,     &! in
&     scatt_aux,     &! in
&     profiles ,     &! in
&     irad_do,       &! in
&     dp,            &! out
&     dm)             ! out 


     !# Integrate source terms
     Call rttov_integratesource (&
&     nwp_levels,    &! in
&     nprofiles,     &! in
&     nfrequencies,  &! in
&     nchannels,     &! in
&     lprofiles,     &! in
&     angles,        &! in
&     scatt_aux,     &! in
&     dp,            &! in
&     dm,            &! in
&     j_do,          &! inout
&     j_up)           ! inout 

  Endif

  !# Integrate radiances
  irad_do(1:nchannels) = irad_space(1:nchannels)
  Do ilayer = 1, nwp_levels
     irad_do(:) = irad_do(:) * scatt_aux % tau(:,ilayer) + j_do(:,ilayer)
!    irad_do_tmp(:,ilayer) =  irad_do(:)
  Enddo

  !# Calculate upwelling radiances at the top of each layer
  tau_t(:) = 1._JPRB
! irad_up_tmp(:,:) = 0.
  Do  jlayer = nwp_levels, 1, -1
     tau_t(:) = tau_t(:) * scatt_aux % tau(:,jlayer)
     cld_radiance % bt(:)  = cld_radiance % bt(:) * scatt_aux % tau(:,jlayer) + j_up(:,jlayer)
!    irad_up_tmp(:,jlayer) = cld_radiance % bt(:) + (irad_sfc(:) + scatt_aux % ref_cld(:) * irad_do(:)) * tau_t(:)
  Enddo
  cld_radiance % bt(:) = cld_radiance % bt(:) + (irad_sfc(:) + scatt_aux % ref_cld(:) * irad_do(:)) * tau_t(:)
  IF (LHOOK) CALL DR_HOOK('RTTOV_EDDINGTON',1,ZHOOK_HANDLE)

End Subroutine rttov_eddington
