Interface
!
Subroutine Rttov_scatt_k  ( &
     errorstatus, & ! out
     nfrequencies,& ! in
     nchannels,   & ! in
     nbtout,      & ! in
     nprofiles,   & ! in
     channels,    & ! in
     polarisations,& ! in
     lprofiles,   & ! in
     profiles,    & ! in
     cld_profiles,& ! in
     coef_rttov,  & ! in
     coef_scatt,  & ! in
     switchrad,   & ! in
     calcemiss,   & ! in
     emissivity,  & ! inout
     profiles_k ,    & ! inout
     cld_profiles_k ,& ! inout
     emissivity_k ,  & ! inout
     cld_radiance)     ! inout

  ! Description:
  ! K of routine
  ! to compute microwave multi-channel radiances and brightness
  ! temperatures for many profiles per call in a cloudy and/or rainy sky.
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
  !    Copyright 2003, EUMETSAT, All Rights Reserved.
  !

  ! Method :
  ! ------
  ! - Chevallier, F., and P. Bauer, 2003:
  !     Model rain and clouds over oceans:comparison with SSM/I observations. Mon. Wea. Rev., 131, 1240-1255.
  ! - Moreau, E., P. Bauer and F. Chevallier, 2002: Microwave radiative transfer modeling in clouds and precipitation.
  !     Part II: Model evaluation.
  !     NWP SAF Report No. NWPSAF-EC-TR-006, 27 pp.
  !
  ! According to the argument switchrad the main input total or bt is used
  ! switchrad == true    bt is the input, brightness temperature
  ! switchrad == false   total is the input, radiance
  !
  ! The K outputs cld_profiles_k , profiles_k  and emissivity_k  should be
  ! allocated and initialised before calling the subroutine
  ! 
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       09/2003   Initial version (F. Chevallier)
  !  1.1       15/1/04   Added Polarimetry interface to rttov calls
  !                      but not made fully polarimetric (R Saunders)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  ! Declarations:

  Use rttov_const, Only :   &
       errorstatus_success ,&
       errorstatus_fatal   ,&
       overlap_scheme
       
  Use rttov_types, Only :    &
       rttov_coef           ,&
       rttov_scatt_coef     ,&
       profile_Type         ,&
       profile_cloud_Type   ,&
       radiance_cloud_Type

  Use parkind1, Only : jpim     ,jprb
  Implicit None

  !subroutine arguments:
  Integer(Kind=jpim),    Intent(in)    :: nbtout	! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nfrequencies	! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nchannels	! Number of output radiances
                                                       !  (= channels used * profiles) 
  Integer(Kind=jpim),    Intent(in)    :: nprofiles	! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: channels(nfrequencies)      ! Channel indices
  Integer(Kind=jpim),    Intent(in)    :: polarisations(nchannels,3)      ! Channel indices
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nfrequencies)     ! Profiles indices
  Logical,             Intent(in)    :: switchrad  ! true if input is BT
  Type(profile_Type),  Intent(inout)     :: profiles(nprofiles)
  Type(profile_cloud_Type), Intent(in)   :: cld_profiles(nprofiles)
  Type(rttov_coef),    Intent(in)    :: coef_rttov
  Type(rttov_scatt_coef),Intent(in)  :: coef_scatt
  Logical,             Intent(in)    :: calcemiss(nchannels)
  Real(Kind=jprb),                Intent(inout) :: emissivity(nchannels)
  Type(radiance_cloud_type), Intent(inout)   :: cld_radiance! in because of meme allocation


  Type(profile_Type),        Intent(inout) :: profiles_k(nchannels)
  Type(profile_cloud_Type),  Intent(inout) :: cld_profiles_k(nchannels)
  Real(Kind=jprb),                      Intent(inout) :: emissivity_k(nchannels)
  Integer(Kind=jpim),                   Intent(out)   :: errorstatus(nprofiles)
End Subroutine Rttov_scatt_k
End Interface
