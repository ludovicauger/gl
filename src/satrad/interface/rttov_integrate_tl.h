Interface
Subroutine rttov_integrate_tl( &
 & addcosmic,     &! in
 & addaerosl,     &
 & addclouds,     &
 & nchannels,     &! in
 & nprofiles,     &! in
 & nstreams ,     &! in
 & angles,        &! in
 & channels,      &! in
 & lprofiles,     &! in
 & emissivity,    &! in
 & emissivity_tl,    &! in
 & reflectivity,     &! in
 & reflectivity_tl,  &! in
 & fresnrefl,        &! in
 & fresnrefl_tl,     &! in
 & sunglint,         &! in
 & sunglint_tl,      &! in
 & transmission,     &! in
 & transmission_tl,  &! in
 & transmission_scatt_ir_stream,&
 & transmission_scatt_ir_stream_tl,&
 & profiles,         &! in
 & profiles_tl,      &! in
 & aux_prof,         &! in
 & aux_prof_tl,      &! in
 & coef,             &! in
 & raytracing,       &! in
 & raytracing_tl,    &! in
 & ircld,            &! in
 & ircld_tl,         &! in
 & rad ,             &! in
 & auxrad ,          &! in
 & auxrad_stream,    &! in
 & auxrad_stream_tl, &! in
 & rad_tl           ) ! inout  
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
Use rttov_types, Only :             &
 & geometry_Type              , &
 & rttov_coef                 , &
 & profile_Type               , &
 & profile_aux                , &
 & transmission_Type          , &
 & transmission_scatt_ir_type , &
 & sunglint_type              , &
 & radiance_Type              , &
 & ircld_type                 , &
 & raytracing_type            , &
 & radiance_aux  
Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
Implicit None
Logical,             Intent(in)    :: addcosmic
Logical,             Intent(in)    :: addaerosl
Logical,             Intent(in)    :: addclouds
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
Type(profile_Type),  Intent(in)  ,Target    :: profiles                    (nprofiles)
Type(profile_aux) ,  Intent(in)  ,Target    :: aux_prof                    (nprofiles)
Type(transmission_Type)          ,Intent(in):: transmission                
type(transmission_scatt_ir_type) ,intent(in):: transmission_scatt_ir_stream
Type(ircld_type)                 ,intent(in):: ircld
Type(raytracing_type)            ,intent(in):: raytracing
Type(sunglint_Type)              ,Intent(in):: sunglint                    (nprofiles)
Type(radiance_Type), Intent(in)    :: rad
Type(radiance_aux),  Intent(inout) :: auxrad
Type(radiance_aux),  Intent(inout) :: auxrad_stream
Real(Kind=jprb),                Intent(in)    :: emissivity_tl(nchannels)
Real(Kind=jprb),                Intent(in)    :: reflectivity_tl(nchannels)
Real(Kind=jprb),                Intent(in)    :: fresnrefl_tl(nchannels)
Type(profile_Type),  Intent(in) ,Target   :: profiles_tl(nprofiles)
Type(profile_aux) ,  Intent(in) ,Target   :: aux_prof_tl(nprofiles)
Type(transmission_Type)          ,Intent(in)      :: transmission_tl               
type(transmission_scatt_ir_type) ,intent(in)      :: transmission_scatt_ir_stream_tl
Type(ircld_type)                 ,intent(in)      :: ircld_tl
Type(raytracing_type)            ,intent(in)      :: raytracing_tl
Type(radiance_Type)              ,Intent(inout)   :: rad_tl ! in because of mem allocation
Type(sunglint_Type)              ,Intent(in)      :: sunglint_tl                    (nprofiles)
Type(radiance_aux),  Intent(inout) :: auxrad_stream_tl
End Subroutine
End Interface
