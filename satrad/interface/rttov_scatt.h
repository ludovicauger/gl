Interface
!
Subroutine rttov_scatt( &
     errorstatus, & ! out
     nfrequencies,& ! in
     nchannels,   & ! in
     nbtout,      & ! in
     nprofiles,   & ! in
     channels,    & ! in
     polarisations,& ! in
     lprofiles,   & ! in
     profiles,    & ! inout  (to invalid clw absorption)
     cld_profiles,& ! in
     coef_rttov,  & ! in
     coef_scatt,  & ! in
     calcemiss,   & ! in
     emissivity,  & ! inout
     transmission,& ! out
     cld_radiance ) ! inout
  ! Description:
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
  !    Copyright 2002, EUMETSAT, All Rights Reserved.
  !
  ! Method / Validation :
  ! --------------------
  ! - Chevallier, F., and P. Bauer, 2003:
  !     Model rain and clouds over oceans:comparison with SSM/I observations. Mon. Wea. Rev., 131, 1240-1255.
  ! - Bauer, P., 2002: Microwave radiative transfer modeling in clouds and precipitation.
  !     Part I: Model description.
  !     NWP SAF Report No. NWPSAF-EC-TR-005, 21 pp.
  ! - Moreau, E., P. Bauer and F. Chevallier, 2002: Microwave radiative transfer modeling in clouds and precipitation.
  !     Part II: Model evaluation.
  !     NWP SAF Report No. NWPSAF-EC-TR-006, 27 pp.
  ! - Moreau, E., P. Bauer, and F. Chevallier, 2003:
  !     Variational retrieval of rain profiles from spaceborne passive microwave radiance observations.
  !     J. Geophys. Res., 108(D16), 4521, doi:10.1029/2002JD003315.
  ! - Moreau, E., P. Lopez, P. Bauer, A. M. Tompkins, M. Janiskova and F. Chevallier, 2003:
  !     Variational retrieval of temperature and humidity profiles
  !     using rain rates versus microwave brightness temperatures.
  !     Q. J. R. Meteor. Soc., in press.
  ! - Smith, E. A., P. Bauer, F. S. Marzano, C. D. Kummerow, D. McKague, A. Mugnai, G. Panegrossi, 2002:
  !     Intercomparison of microwave radiative transfer models for precipitating clouds.
  !     IEEE Trans. Geosci. Remote Sens. 40, 541-549.
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       09/2002   Initial version (F. Chevallier)
  !  1.1       05/2003   New F90 code with structures (F. Chevallier)
  !                      Add new variables in scatt_aux type (E. Moreau)
  !  1.2       15/1/04   Added Polarimetry interface to rttov calls
  !                      but not made fully polarimetric (R Saunders)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :   &
       sensor_id_mw        ,&
       errorstatus_success ,&
       errorstatus_fatal 

  ! Imported Type Definitions:
  Use rttov_types, Only :    &
       rttov_coef           ,&
       rttov_scatt_coef     ,&
       geometry_Type        ,&
       profile_Type         ,&
       profile_cloud_Type   ,&
       profile_scatt_aux    ,&
       transmission_Type    ,&
       radiance_Type        ,&
       radiance_cloud_Type

  Use parkind1, Only : jpim     ,jprb
  Implicit None

#include "rttov_direct.h"

  !subroutine arguments:

  Integer(Kind=jpim),    Intent(in)    :: nbtout	! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nfrequencies	! Number of output radiances
  Integer(Kind=jpim),    Intent(in)    :: nchannels	! Number of output radiances
                                                       !  (= channels used * profiles) 
  Integer(Kind=jpim),    Intent(in)    :: nprofiles	! Number of profiles
  Integer(Kind=jpim),    Intent(in)    :: channels(nfrequencies)      ! Channel indices
  Integer(Kind=jpim),    Intent(in)    :: polarisations(nchannels,3)      ! Channel indices
  Integer(Kind=jpim),    Intent(in)    :: lprofiles(nfrequencies)     ! Profiles indices
  Type(profile_Type),       Intent(inout) :: profiles(nprofiles)    ! Profiles on RTTOV levels
  Type(profile_cloud_Type), Intent(in)    :: cld_profiles(nprofiles)! Cloud profiles on NWP levels
  Type(rttov_coef),         Intent(in)    :: coef_rttov             ! RTTOV Coefficients
  Type(rttov_scatt_coef),   Intent(in)    :: coef_scatt             ! RTTOV_SCATT Coefficients
  Logical,                  Intent(in)    :: calcemiss(nchannels)   ! switch for emmissivity calc.
  Real(Kind=jprb),                     Intent(inout) :: emissivity(nchannels)  ! surface emmissivity 
  Type(radiance_cloud_Type),Intent(inout) :: cld_radiance           ! radiances (mw/cm-1/ster/sq.m)
  Type(transmission_Type),  Intent(inout) :: transmission           ! transmittance from surface
  Integer(Kind=jpim),                  Intent(out)   :: errorstatus(nprofiles)	! return flag

End Subroutine rttov_scatt
End Interface
