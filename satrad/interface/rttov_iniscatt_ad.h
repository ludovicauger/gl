Interface
!
Subroutine rttov_iniscatt_ad (&
     & nfrequencies, &     ! in
     & nprofiles,    &     ! in
     & nchannels,    &     ! in
     & channels,     &     ! in
     & polarisations,&     ! in
     & lprofiles,    &     ! in
     & profiles,     &     ! in  
     & profiles_ad,  &     ! inout
     & cld_profiles, &     ! in 
     & cld_profiles_ad, &  ! inout 
     & coef_rttov,   &     ! in
     & coef_scatt,   &     ! in
     & transmission, &     ! in
     & transmission_ad, &  ! inout
     & angles,       &     ! out
     & scatt_aux,    &     ! inout
     & scatt_aux_ad, &     ! inout
     & cld_radiance, &     ! inout
     & cld_radiance_ad )   ! inout

  !
  ! Description:
  ! AD of routine to
  ! Calculate some variables related to the input precipitation profile
  !
  ! Copyright:
  !    This software was developed within the context of
  !    the EUMETSAT Satellite Application Facility on
  !    Numerical Weather Prediction (NWP SAF), under the
  !    Cooperation Agreement dated 25 November 1998, between
  !    EUMETSAT and the Met Office, UK, by one or more painiscattrtners
  !    within the NWP SAF. The partners in the NWP SAF are
  !    the Met Office, ECMWF, KNMI and MeteoFrance.
  !
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !   1.0    09/2002      Initial version (F. Chevallier)
  !   1.1    05/2003      RTTOV7.3 compatible (F. Chevallier)
  !   1.2    07/2003      + call iniedd
  !   1.3    03/2004      Added polarimetry code ( R Saunders)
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
       rttov_coef           ,&
       rttov_scatt_coef     ,&
       transmission_type    ,&
       geometry_Type        ,&
       profile_scatt_aux    ,&
       radiance_cloud_Type  ,&
       profile_Type         ,&
       profile_cloud_Type  


  ! Imported Parameters:
  Use rttov_const, Only:    &
       errorstatus_fatal,   &
       deg2rad,             &
       gravity,             &
       pressure_top,        &
       rgp,                 &
       rm,                  &
       rho_rain,            &
       rho_snow,            &
       nangle_scatt,        &
       mue_scatt,           &
       weight_scatt,        &
       ccthres

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies        ! Number of channels
  Integer(Kind=jpim),                  Intent(in)    :: nchannels           ! Number of radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles               ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: channels(nfrequencies)   ! Channel indices
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nfrequencies)  ! Profiles indices
  Integer(Kind=jpim),                  Intent(in)    :: polarisations(nchannels,3)  ! Polar indices
  Type(profile_Type),       Intent(in)    :: profiles(nprofiles)     ! Atmospheric profiles
  Type(profile_Type),       Intent(inout) :: profiles_ad(nprofiles)     ! Atmospheric profiles
  Type(rttov_coef),         Intent(in)    :: coef_rttov              ! RTTOV Coefficients
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt              ! RTTOV_SCATT Coefficients
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles) ! Cloud profiles on NWP levels
  Type(profile_cloud_Type), Intent(inout) :: cld_profiles_ad(nprofiles) ! Cloud profiles on NWP levels
  Type(transmission_Type),  Intent(in)    :: transmission            ! transmittances and od
  Type(transmission_Type),  Intent(inout) :: transmission_ad         ! transmittances and od
  Type(geometry_Type),      Intent(out)   :: angles(nprofiles)       ! angles
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux               ! auxiliary profile variables
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux_ad            ! auxiliary profile variables
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance            ! radiances
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance_ad         ! radiances

End Subroutine rttov_iniscatt_ad
End Interface
