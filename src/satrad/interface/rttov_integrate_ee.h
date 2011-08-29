Interface
Subroutine rttov_integrate_ee( &
 & addcosmic,     &! in
 & addaerosl,     &! in
 & addclouds,     &! in
 & nchannels,     &! in
 & nprofiles,     &! in
 & nstreams ,     &! in
 & angles,        &! in
 & channels,      &! in
 & lprofiles,     &! in
 & emissivity,    &! in
 & reflectivity,  &! in
 & fresnrefl,     &! in
 & sunglint,      &! in
 & transmission,  &! in
 & transmission_scatt_ir_stream,&
 & profiles,      &! in
 & aux_prof,      &! in
 & coef,          &! in
 & raytracing  ,  &! in
 & ircld,         &! in
 & rad,           &! inout
 & auxrad,        &
 & auxrad_stream) ! inout 
Use rttov_const, only :   &
 & sensor_id_po   ,   &
 & surftype_land  ,   &
 & surftype_sea   ,   &
 & deg2rad        ,   &
 & pi             ,   &
 & rt8_mode       ,   &
 & min_tau        ,   &
 & min_od
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
Use rttov_types, Only : &
 & rttov_coef        ,&
 & geometry_Type     ,&
 & profile_Type      ,&
 & profile_aux       ,&
 & transmission_Type ,&
 & transmission_scatt_ir_type       ,   &
 & sunglint_type     ,&
 & radiance_Type     ,&
 & ircld_type        ,&
 & raytracing_type   ,&
 & radiance_aux 
Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
Implicit None
Logical,             Intent(in)    :: addcosmic   ! switch for adding cosmic background
Logical,             Intent(in)    :: addaerosl
Logical,             Intent(in)    :: addclouds
Integer(Kind=jpim),  Intent(in)    :: nchannels               ! Number of output radiances
Integer(Kind=jpim),  Intent(in)    :: nprofiles               ! Number of profiles
Integer(Kind=jpim),  Intent(in)    :: nstreams                ! 
Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)     ! Channel indices
Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)    ! Profiles indices
Real(Kind=jprb),     Intent(in)    :: emissivity(nchannels)   ! surface emmissivity
Real(Kind=jprb),     Intent(in)    :: reflectivity(nchannels) ! surface reflectivity
Real(Kind=jprb),     Intent(in)    :: fresnrefl(nchannels)
Type(geometry_Type), Intent(in)    :: angles(nprofiles)       ! geometry angles
Type(ircld_type)                   :: ircld
Type(raytracing_type),intent(in)   :: raytracing
Type(sunglint_Type), Intent(in)    :: sunglint(nprofiles)
Type(transmission_Type), Intent(in):: transmission            ! transmittances and single-layer od
type(transmission_scatt_ir_type) , intent(inout)  :: transmission_scatt_ir_stream
Type(radiance_aux),  Intent(inout) :: auxrad_stream
Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles) ! Profiles
Type(profile_aux) ,  Intent(in) ,Target   :: aux_prof(nprofiles) ! auxillary profiles info.
Type(rttov_coef),    Intent(in)    :: coef
Type(radiance_Type), Intent(inout) :: rad    ! radiances (mw/cm-1/ster/sq.m) and BTs
Type(radiance_aux),  Intent(inout) :: auxrad ! auxillary radiances
End Subroutine
End Interface
