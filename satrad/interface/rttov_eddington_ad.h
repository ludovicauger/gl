Interface
!
Subroutine rttov_eddington_ad ( &
     nfrequencies,     & ! in
     nchannels,        & ! in
     nprofiles,        & ! in
     lprofiles,        & ! in
     angles,           & ! in
     profiles,         & ! in
     profiles_ad,      & ! inout
     cld_profiles,     & ! in
     coef,             & ! in
     scatt_aux,        & ! in
     scatt_aux_ad,     & ! inout
     cld_radiance,     & ! inout
     cld_radiance_ad)    ! inout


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
       rttov_scatt_coef     ,&
       geometry_Type        ,&
       profile_Type         ,&
       profile_cloud_Type   ,&
       profile_scatt_aux    ,&
       radiance_cloud_Type

  ! Imported Parameters:
  Use rttov_const, Only: &
       tcosmic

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
End Subroutine rttov_eddington_ad
End Interface
