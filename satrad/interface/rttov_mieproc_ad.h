Interface
!
Subroutine rttov_mieproc_ad (&
     nprofiles,     &    ! in
     nfrequencies,  &    ! in
     nchannels,     &    ! in
     lprofiles,     &    ! in
     channels,      &    ! in
     nwp_levels,    &    ! in
     cld_profiles,  &    ! in
     cld_profiles_ad,&   ! inout
     coef_rttov,    &    ! in
     coef_scatt,    &    ! in
     scatt_aux,     &    ! inout
     scatt_aux_ad,  &    ! inout
     cld_radiance)       ! inout
  !
  ! Description:
  ! Calculates scattering parameters from Mie tables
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
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !   1.0    09/2002      Initial version (E Moreau)
  !   1.1    05/2003      RTTOV7.3 compatible (F Chevallier)
  !   1.2    07/2003      E Moreau
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:
  Use rttov_types, Only :    &
       rttov_coef           ,&
       profile_scatt_aux    ,&
       profile_cloud_Type   ,&
       radiance_cloud_Type  ,&
       rttov_scatt_coef    

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments
  Integer(Kind=jpim),                  Intent(in)    :: nfrequencies                   ! Number of output radiances
  Integer(Kind=jpim),                  Intent(in)    :: nchannels                       ! Number of output radiances
  !  (= channels used * profiles)
  Integer(Kind=jpim),                  Intent(in)    :: nprofiles                       ! Number of profiles
  Integer(Kind=jpim),                  Intent(in)    :: nwp_levels                      ! number of vertical levels
  Integer(Kind=jpim),                  Intent(in)    :: channels(nchannels)             ! Channel indices
  Integer(Kind=jpim),                  Intent(in)    :: lprofiles(nchannels)            ! Profiles indices
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles)         ! Cloud profiles on NWP levels
  Type(profile_cloud_Type), Intent(inout) :: cld_profiles_ad(nprofiles)         ! Cloud profiles on NWP levels
  Type(rttov_coef),         Intent(in)    :: coef_rttov                      ! RTTOV Coefficients
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt                      ! RTTOV_SCATT Coefficients
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux                       ! auxiliary profile variables
  Type(profile_scatt_aux),  Intent(inout) :: scatt_aux_ad                    ! auxiliary profile variables
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance                    ! radiances

End subroutine rttov_mieproc_ad
End Interface
