Subroutine rttov_alloc_temp( &
      & errorstatus,     &
      & nprofiles,       &
      & nchannels,       &
      & channels,        &
      & addinterp,       &
      & nlevels,         &
      & coef,            &
      & coef_scatt_ir,   &
      & optp,            &
      & addsolar,        &
      & addaerosl,       &
      & addclouds,       &
      & asw,             &
      & temp,            &
      & temp_tl,         &
      & temp_ad,         &
      & temp_k )    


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
  ! Description:
  !    Allocates/deallocates temporary data for rttov_direct
  !

  Use parkind1
  Use rttov_types
  Use rttov_const

  Implicit None

  Integer(Kind=jpim),         Intent(in)    :: nprofiles                    
  Integer(Kind=jpim),         Intent(in)    :: nchannels                    
  Integer(Kind=jpim),         Intent(in)    :: channels(nchannels)   
  Logical,                    Intent(in)    :: addsolar
  Logical,                    Intent(in)    :: addaerosl                    
  Logical,                    Intent(in)    :: addclouds                    
  Logical,                    Intent(in)    :: addinterp                    

  Integer(Kind=jpim),         Intent(in)    :: nlevels
  Type(rttov_coef),           Intent(in)    :: coef                         
  Type(rttov_coef_scatt_ir),  Intent(in)    :: coef_scatt_ir                
  Type(rttov_optpar_ir),      Intent(in)    :: optp                         

  Integer(Kind=jpim),         Intent(out)   :: errorstatus 
  Type(rttov_temp), Optional, Intent(inout) :: temp, temp_tl, temp_ad, temp_k
  Integer(Kind=jpim),         Intent(in)    :: asw

!INTF
  

  If( Present( temp ) )    &
    Call alloc_temp(       &
      & errorstatus,       &
      & nprofiles,         &
      & nchannels,         &
      & channels,          &
      & addinterp,         &
      & nlevels,           &
      & coef,              &
      & coef_scatt_ir,     &
      & optp,              &
      & addsolar,          &
      & addaerosl,         &
      & addclouds,         &
      & asw,               &
      & temp )

  If( errorstatus .ne. errorstatus_success ) Return

  If( Present( temp_tl ) ) &
    Call alloc_temp(       &
      & errorstatus,       &
      & nprofiles,         &
      & nchannels,         &
      & channels,          &
      & addinterp,         &
      & nlevels,           &
      & coef,              &
      & coef_scatt_ir,     &
      & optp,              &
      & addsolar,          &
      & addaerosl,         &
      & addclouds,         &
      & asw,               &
      & temp_tl )

  If( errorstatus .ne. errorstatus_success ) Return

  If( Present( temp_ad ) ) &
    Call alloc_temp(       &
      & errorstatus,       &
      & nprofiles,         &
      & nchannels,         &
      & channels,          &
      & addinterp,         &
      & nlevels,           &
      & coef,              &
      & coef_scatt_ir,     &
      & optp,              &
      & addsolar,          &
      & addaerosl,         &
      & addclouds,         &
      & asw,               &
      & temp_ad )


  If( errorstatus .ne. errorstatus_success ) Return

  If( Present( temp_k ) )  &
    Call alloc_temp(       &
      & errorstatus,       &
      & nchannels,         &
      & nchannels,         &
      & channels,          &
      & addinterp,         &
      & nlevels,           &
      & coef,              &
      & coef_scatt_ir,     &
      & optp,              &
      & addsolar,          &
      & addaerosl,         &
      & addclouds,         &
      & asw,               &
      & temp_k )


  Contains
  
  Subroutine alloc_temp( &
      & errorstatus,     &
      & nprofiles,       &
      & nchannels,       &
      & channels,        &
      & addinterp,       &
      & nlevels,         &
      & coef,            &
      & coef_scatt_ir,   &
      & optp,            &
      & addsolar,        &
      & addaerosl,       &
      & addclouds,       &
      & asw,             &
      & temp )

  Integer(Kind=jpim),       Intent(in)    :: nprofiles                    
  Integer(Kind=jpim),       Intent(in)    :: nchannels                    
  Integer(Kind=jpim),       Intent(in)    :: channels(nchannels)   
  Logical,                  Intent(in)    :: addsolar
  Logical,                  Intent(in)    :: addaerosl                    
  Logical,                  Intent(in)    :: addclouds                    
  Logical,                  Intent(in)    :: addinterp                    

  Integer(Kind=jpim),       Intent(in)    :: nlevels
  Type(rttov_coef),         Intent(in), Target :: coef                         
  Type(rttov_coef_scatt_ir),Intent(in), Target :: coef_scatt_ir                
  Type(rttov_optpar_ir),    Intent(in), Target :: optp                         

  Integer(Kind=jpim),       Intent(out)   :: errorstatus 
  Type(rttov_temp),         Intent(inout) :: temp
  Integer(Kind=jpim),       Intent(in)    :: asw
        
#include "rttov_errorreport.h"
#include "rttov_alloc_prof.h"
#include "rttov_alloc_raytracing.h"
#include "rttov_alloc_predictor.h"
#include "rttov_alloc_opdp_path.h"
#include "rttov_alloc_ircld.h"



  Integer(Kind=jpim)       :: alloc_status(100)
  Logical                  :: addsolar1(nprofiles)
  Character*(*), Parameter :: NameOfRoutine = 'rttov_alloc_temp'
  Character(len=80)        :: errMessage  
  
  errorstatus = errorstatus_success
  
  alloc_status = 0_jpim
  addsolar1    = addsolar

  If( asw .eq. 1_jpim ) Then

!
  Allocate( temp%profiles_COEF(nprofiles), stat = alloc_status(1) )
  Call rttov_alloc_prof( alloc_status(2), nprofiles, temp%profiles_COEF, coef%nlevels, &
  coef_scatt_ir, 1_jpim, blob = temp%profiles_COEF_blob )
  
!
  Call rttov_alloc_raytracing( alloc_status(3), nprofiles, temp%raytracing_COEF, coef%nlevels, &
  1_jpim, blob = temp%raytracing_COEF_blob )
!
  Call rttov_alloc_raytracing( alloc_status(4), nprofiles, temp%raytracing, nlevels, &
  1_jpim, blob = temp%raytracing_blob )
!
  Call rttov_alloc_predictor( alloc_status(5), nprofiles, temp%predictors, coef, 1_jpim, &
    addsolar1, blob = temp%predictors_blob )
!
  Call rttov_alloc_opdp_path( alloc_status(6), temp%opdp_path, nlevels, &
    nchannels, 1_jpim, blob = temp%opdp_path_blob )
!
  Call rttov_alloc_opdp_path( alloc_status(7), temp%opdp_path_COEF, coef%nlevels, &
    nchannels, 1_jpim, blob = temp%opdp_path_COEF_blob )
!
  Call rttov_alloc_ircld( alloc_status(8), nprofiles, temp%ircld, nlevels, &
    1_jpim, addaerosl, addclouds, blob = temp%ircld_blob )

  If( Any( alloc_status .ne. errorstatus_success ) ) Then
    Write( errMessage, '( "rttov_alloc_temp fatal error ")' )
    Call Rttov_ErrorReport( errorstatus_fatal, errMessage, NameOfRoutine )
    Return
  EndIf

  temp%coef          => coef
  temp%coef_scatt_ir => coef_scatt_ir
  temp%optp          => optp
  temp%nchannels     = nchannels
  temp%addsolar      = addsolar
  temp%addaerosl     = addaerosl
  temp%addclouds     = addclouds
  temp%addinterp     = addinterp
  temp%nlevels       = nlevels
  

  Else


!
  Call rttov_alloc_ircld( alloc_status(8), nprofiles, temp%ircld, nlevels, &
    0_jpim, addaerosl, addclouds, blob = temp%ircld_blob )
!
  Call rttov_alloc_opdp_path( alloc_status(7), temp%opdp_path_COEF, coef%nlevels, &
    nchannels, 0_jpim, blob = temp%opdp_path_COEF_blob )
!
  Call rttov_alloc_opdp_path( alloc_status(6), temp%opdp_path, nlevels, &
    nchannels, 0_jpim, blob = temp%opdp_path_blob )
!
  Call rttov_alloc_predictor( alloc_status(5), nprofiles, temp%predictors, coef, 0_jpim, &
    addsolar1, blob = temp%predictors_blob )
!
  Call rttov_alloc_raytracing( alloc_status(4), nprofiles, temp%raytracing, nlevels, &
  0_jpim, blob = temp%raytracing_blob )
!
  Call rttov_alloc_raytracing( alloc_status(3), nprofiles, temp%raytracing_COEF, coef%nlevels, &
  0_jpim, blob = temp%raytracing_COEF_blob )
!
  Call rttov_alloc_prof( alloc_status(2), nprofiles, temp%profiles_COEF, coef%nlevels, &
  coef_scatt_ir, 0_jpim, blob = temp%profiles_COEF_blob )
  DeAllocate( temp%profiles_COEF, stat = alloc_status(1) )


  If( Any( alloc_status .ne. errorstatus_success ) ) Then
    Write( errMessage, '( "rttov_alloc_temp fatal error ")' )
    Call Rttov_ErrorReport( errorstatus_fatal, errMessage, NameOfRoutine )
    Return
  EndIf



  EndIf

  End Subroutine
  
End Subroutine
