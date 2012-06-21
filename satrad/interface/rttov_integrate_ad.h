Interface
Subroutine rttov_integrate_ad( &
 & addcosmic,     &! in
 & addaerosl,     &
 & addclouds,     &
 & switchrad,     &! in
 & nchannels,     &! in
 & nprofiles,     &! in
 & nstreams ,     &! in
 & angles,        &! in
 & channels,      &! in
 & lprofiles,     &! in
 & emissivity,    &! in
 & emissivity_ad,    &! inout
 & reflectivity,     &! in
 & reflectivity_ad,  &! inout
 & fresnrefl   ,     &! in
 & fresnrefl_ad   ,  &! inout
 & sunglint,         &
 & sunglint_ad,      &
 & transmission,     &! in
 & transmission_ad,  &! inout
 & transmission_scatt_ir_stream,&
 & transmission_scatt_ir_stream_ad,&
 & profiles,         &! in
 & profiles_ad,      &! inout
 & aux_prof,         &! in
 & aux_prof_ad,      &! inout
 & coef,             &! in
 & raytracing,       &! in
 & raytracing_ad,    &! in
 & ircld,            &! in
 & ircld_ad,         &! in
 & rad ,             &! in
 & auxrad ,          &! in
 & auxrad_stream,    &! in
 & auxrad_stream_ad, &! in
 & rad_ad           ) ! inout 
Use rttov_const, only :   &
 & sensor_id_po,   &
 & surftype_land  ,   &
 & surftype_sea   ,   &
 & deg2rad        ,   &
 & pi             ,   &
 & rt8_mode       ,   &
 & min_tau        ,   &
 & min_od
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
Use rttov_types, Only : &
 & geometry_Type  ,&
 & rttov_coef     ,&
 & profile_Type   ,&
 & profile_aux    ,&
 & transmission_type, &
 & transmission_scatt_ir_type , &
 & sunglint_type , &
 & radiance_Type  ,&
 & ircld_type                 , &
 & raytracing_type            , &
 & radiance_aux 
Use parkind1, Only : jpim     ,jprb
Implicit None
Logical,             Intent(in)    :: addcosmic
Logical,             Intent(in)    :: addaerosl
Logical,             Intent(in)    :: addclouds
Logical,             Intent(in)    :: switchrad  ! true if input is BT
Integer(Kind=jpim),  Intent(in)    :: nchannels
Integer(Kind=jpim),  Intent(in)    :: nprofiles
Integer(Kind=jpim),  Intent(in)    :: nstreams                ! 
Integer(Kind=jpim),  Intent(in)    :: channels(nchannels)
Integer(Kind=jpim),  Intent(in)    :: lprofiles(nchannels)
Real(Kind=jprb),     Intent(in)    :: emissivity(nchannels)
Real(Kind=jprb),     Intent(in)    :: reflectivity(nchannels)
Real(Kind=jprb),     Intent(in)    :: fresnrefl(nchannels)
Type(geometry_Type), Intent(in)    :: angles(nprofiles)  ! geometry angles
Type(rttov_coef),    Intent(in)    :: coef
Type(profile_Type),  Intent(in) ,Target   :: profiles(nprofiles)
Type(profile_aux) ,  Intent(in) ,Target   :: aux_prof(nprofiles)
Type(transmission_Type), Intent(in):: transmission
type(transmission_scatt_ir_type) ,intent(in):: transmission_scatt_ir_stream
Type(ircld_type)                 ,intent(in):: ircld
Type(raytracing_type)            ,intent(in):: raytracing
Type(sunglint_type),  Intent(in)   :: sunglint(nprofiles)
Type(sunglint_type),  Intent(inout):: sunglint_ad(nprofiles)
Type(radiance_Type), Intent(in)    :: rad
Type(radiance_aux),  Intent(in)    :: auxrad
Type(radiance_aux),  Intent(inout) :: auxrad_stream
Type(radiance_aux),  Intent(inout) :: auxrad_stream_ad
Real(Kind=jprb),                Intent(inout)  :: emissivity_ad(nchannels)
Real(Kind=jprb),                Intent(inout)  :: reflectivity_ad(nchannels)
Real(Kind=jprb),                Intent(inout)  :: fresnrefl_ad(nchannels)
Type(profile_Type),  Intent(inout) ,Target   :: profiles_ad(nprofiles)
Type(profile_aux) ,  Intent(inout) ,Target   :: aux_prof_ad(nprofiles)
Type(transmission_Type), Intent(inout) :: transmission_ad
type(transmission_scatt_ir_type) ,intent(inout)      :: transmission_scatt_ir_stream_ad
Type(ircld_type)                 ,intent(inout)      :: ircld_ad
Type(raytracing_type)            ,intent(inout)      :: raytracing_ad
Type(radiance_Type), Intent(inout)  :: rad_ad
End Subroutine
End Interface
