!
Subroutine rttov_alloc_transmission (errorstatus,transmission,nlevels,nchannels, &
  & asw,nstreams,calc,init,blob)
  ! Description:
  ! allocation/deallocation of a profile structure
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
  !    Copyright 2007, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       01/12/2002  New F90 code 
  !  1.1       11/10/2007  Add addclouds, addaerosl, init logicals
  !                        nullify unused pointers P.Marguinaud
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :     &
         & ncldtyp       ,     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only :       &
        & transmission_Type,         &
        & blob_type

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Type(transmission_type), Intent(inout) :: transmission
  Integer(Kind=jpim), Intent(in) :: nlevels              ! number of levels
  Integer(Kind=jpim), Intent(in) :: nchannels
  Integer(Kind=jpim), Intent(in), Optional :: nstreams
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in), optional :: calc
  Logical, Intent(in), optional :: init
  Type(blob_type), intent(inout), optional :: blob

!INTF

#include "rttov_errorreport.h"


  ! Local Arrays and Scalars:
  Integer(Kind=jpim), Parameter :: n_ios = 100
  Integer(Kind=jpim)            :: alloc_status(n_ios)
  Integer(Kind=jpim)            :: iaer , icld
  Integer(Kind=jpim)            :: ios
  Integer(Kind=jpim)            :: j
  Character (len=80) :: errMessage
  Character (len=24) :: NameOfRoutine = 'rttov_alloc_transmission'
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  Logical :: init1, calc1

  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',0_jpim,ZHOOK_HANDLE)

  init1 = .false.
  If( Present( init ) ) init1 = init
  calc1 = .false.
  If( Present( calc ) ) calc1 = calc

  If( calc1 .and. ( .not. Present( nstreams ) ) ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "allocation not supported without nstreams")' )
    Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
    IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)
    Return
  EndIf
  

  alloc_status(:) = 0
  errorstatus = errorstatus_success



  If( asw .eq. 1 ) Then

    If( calc1 ) Then
      Nullify( transmission % tau_surf )     
      Nullify( transmission % tau_layer )  
      Nullify( transmission % od_layer )    
      Nullify( transmission % od_singlelayer ) 
      Nullify( transmission % odsun_singlelayer )
      Nullify( transmission % tausun_surf )    
      Nullify( transmission % tausun_layer ) 
      Nullify( transmission % od_sfrac )
      Nullify( transmission % odsun_sfrac )
      Nullify( transmission % od_frac_ac )
      Nullify( transmission % odsun_frac_ac )
      Nullify( transmission % tau_surf_ac )
      Nullify( transmission % tau_surf_acsun )
      Nullify( transmission % tau_ref_surf_ac )
      Nullify( transmission % tau_ref_surf_acsun )
      Nullify( transmission % od_frac_t )
      Nullify( transmission % odsun_frac_t )
      Nullify( transmission % tau_surf_t )
      Nullify( transmission % tausun_surf_t )
      Nullify( transmission % tau_ref_surf_t )
      Nullify( transmission % tausun_ref_surf_t )
    Else
      Nullify( transmission % tau_total )      
      Nullify( transmission % tau_layers )   
    EndIf

  EndIf



  If( Present( blob ) ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "blob allocation not supported")' )
    Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
    IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)
    Return
  EndIf


  If( Present( blob ) .and. ( asw .eq. 1 ) ) Then
  
#include "nullify_blob.h"

    Allocate( blob%rlshv( nlevels, 0 : nstreams, nchannels, 5 ), stat = alloc_status(1) ) 
    Allocate( blob%rshv( 0 : nstreams, nchannels, 16 ), stat = alloc_status(2) ) 
  
    
    
    transmission % tau_layer          => blob%rlshv( :, :, :, 1 )
    transmission % od_layer           => blob%rlshv( :, :, :, 2 )   
    transmission % od_singlelayer     => blob%rlshv( :, :, :, 3 )
    transmission % odsun_singlelayer  => blob%rlshv( :, :, :, 4 )
    transmission % tausun_layer       => blob%rlshv( :, :, :, 5 )
    
    transmission % od_sfrac           => blob%rshv( :, :, 1 )
    transmission % odsun_sfrac        => blob%rshv( :, :, 2 )
    transmission % tau_surf           => blob%rshv( :, :, 3 )    
    transmission % tausun_surf        => blob%rshv( :, :, 4 )   
    transmission % od_frac_ac         => blob%rshv( :, :, 5 )
    transmission % odsun_frac_ac      => blob%rshv( :, :, 6 )
    transmission % tau_surf_ac        => blob%rshv( :, :, 7 )
    transmission % tau_surf_acsun     => blob%rshv( :, :, 8 )
    transmission % tau_ref_surf_ac    => blob%rshv( :, :, 9 )
    transmission % tau_ref_surf_acsun => blob%rshv( :, :, 10 )
    transmission % od_frac_t          => blob%rshv( :, :, 11 )
    transmission % odsun_frac_t       => blob%rshv( :, :, 12 )
    transmission % tau_surf_t         => blob%rshv( :, :, 13 )
    transmission % tausun_surf_t      => blob%rshv( :, :, 14 )
    transmission % tau_ref_surf_t     => blob%rshv( :, :, 15 )
    transmission % tausun_ref_surf_t  => blob%rshv( :, :, 16 )

    
    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem allocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
  EndIf 
   
  If( Present( blob ) .and. ( asw .eq. 0 ) ) Then
   
    
#include "deallocate_blob.h"    
#include "nullify_blob.h"

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem deallocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
    
    
  EndIf
  
  
  
  If( ( .not. Present( blob ) ) .and. ( asw .eq. 1 ) .and. ( .not. calc1 ) ) Then
    Allocate( transmission % tau_layers( nlevels, nchannels ), stat = alloc_status(1) )
    Allocate( transmission % tau_total( nchannels ), stat = alloc_status(2) )

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem allocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
       
  EndIf    

 
  
  If( ( .not. Present( blob ) ) .and. ( asw .eq. 0 ) .and. ( .not. calc1 ) ) Then
    
    DeAllocate( transmission % tau_layers, stat = alloc_status(1) )
    DeAllocate( transmission % tau_total, stat = alloc_status(2) )

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem deallocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
   
   
  EndIf
 
  If( ( .not. Present( blob ) ) .and. ( asw .eq. 1 ) .and. calc1 ) Then

    Allocate( transmission % tau_layer        ( nlevels, 0 : nstreams, nchannels ), stat = alloc_status(1) )
    Allocate( transmission % od_layer         ( nlevels, 0 : nstreams, nchannels ), stat = alloc_status(2) )
    Allocate( transmission % od_singlelayer   ( nlevels, 0 : nstreams, nchannels ), stat = alloc_status(3) )
    Allocate( transmission % odsun_singlelayer( nlevels, 0 : nstreams, nchannels ), stat = alloc_status(4) )
    Allocate( transmission % tausun_layer     ( nlevels, 0 : nstreams, nchannels ), stat = alloc_status(5) )
    
    Allocate( transmission % od_sfrac           ( 0 : nstreams, nchannels ), stat = alloc_status(6) )
    Allocate( transmission % odsun_sfrac        ( 0 : nstreams, nchannels ), stat = alloc_status(7) )
    Allocate( transmission % tau_surf           ( 0 : nstreams, nchannels ), stat = alloc_status(8) )
    Allocate( transmission % tausun_surf        ( 0 : nstreams, nchannels ), stat = alloc_status(9) )
    Allocate( transmission % od_frac_ac         ( 0 : nstreams, nchannels ), stat = alloc_status(10) )
    Allocate( transmission % odsun_frac_ac      ( 0 : nstreams, nchannels ), stat = alloc_status(11) )
    Allocate( transmission % tau_surf_ac        ( 0 : nstreams, nchannels ), stat = alloc_status(12) )
    Allocate( transmission % tau_surf_acsun     ( 0 : nstreams, nchannels ), stat = alloc_status(13) )
    Allocate( transmission % tau_ref_surf_ac    ( 0 : nstreams, nchannels ), stat = alloc_status(14) )
    Allocate( transmission % tau_ref_surf_acsun ( 0 : nstreams, nchannels ), stat = alloc_status(15) )
    Allocate( transmission % od_frac_t          ( 0 : nstreams, nchannels ), stat = alloc_status(16) )
    Allocate( transmission % odsun_frac_t       ( 0 : nstreams, nchannels ), stat = alloc_status(17) )
    Allocate( transmission % tau_surf_t         ( 0 : nstreams, nchannels ), stat = alloc_status(18) )
    Allocate( transmission % tausun_surf_t      ( 0 : nstreams, nchannels ), stat = alloc_status(19) )
    Allocate( transmission % tau_ref_surf_t     ( 0 : nstreams, nchannels ), stat = alloc_status(20) )
    Allocate( transmission % tausun_ref_surf_t  ( 0 : nstreams, nchannels ), stat = alloc_status(21) )

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem allocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
       
  EndIf    

 
  
  If( ( .not. Present( blob ) ) .and. ( asw .eq. 0 ) .and. calc1 ) Then
    
    DeAllocate( transmission % tau_layer        , stat = alloc_status(1) )
    DeAllocate( transmission % od_layer         , stat = alloc_status(2) )
    DeAllocate( transmission % od_singlelayer   , stat = alloc_status(3) )
    DeAllocate( transmission % odsun_singlelayer, stat = alloc_status(4) )
    DeAllocate( transmission % tausun_layer     , stat = alloc_status(5) )
    
    DeAllocate( transmission % od_sfrac           , stat = alloc_status(6) )
    DeAllocate( transmission % odsun_sfrac        , stat = alloc_status(7) )
    DeAllocate( transmission % tau_surf           , stat = alloc_status(8) )
    DeAllocate( transmission % tausun_surf        , stat = alloc_status(9) )
    DeAllocate( transmission % od_frac_ac         , stat = alloc_status(10) )
    DeAllocate( transmission % odsun_frac_ac      , stat = alloc_status(11) )
    DeAllocate( transmission % tau_surf_ac        , stat = alloc_status(12) )
    DeAllocate( transmission % tau_surf_acsun     , stat = alloc_status(13) )
    DeAllocate( transmission % tau_ref_surf_ac    , stat = alloc_status(14) )
    DeAllocate( transmission % tau_ref_surf_acsun , stat = alloc_status(15) )
    DeAllocate( transmission % od_frac_t          , stat = alloc_status(16) )
    DeAllocate( transmission % odsun_frac_t       , stat = alloc_status(17) )
    DeAllocate( transmission % tau_surf_t         , stat = alloc_status(18) )
    DeAllocate( transmission % tausun_surf_t      , stat = alloc_status(19) )
    DeAllocate( transmission % tau_ref_surf_t     , stat = alloc_status(20) )
    DeAllocate( transmission % tausun_ref_surf_t  , stat = alloc_status(21) )

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem deallocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
   
   
  EndIf
 
 


  If( init1 .and. ( asw .eq. 1 ) ) Then
    If( calc1 ) Then
      transmission % tau_surf           = 0._jprb     
      transmission % tau_layer          = 0._jprb  
      transmission % od_layer           = 0._jprb    
      transmission % od_singlelayer     = 0._jprb 
      transmission % odsun_singlelayer  = 0._jprb
      transmission % tausun_surf        = 0._jprb    
      transmission % tausun_layer       = 0._jprb 
      transmission % od_sfrac           = 0._jprb
      transmission % odsun_sfrac        = 0._jprb
      transmission % od_frac_ac         = 0._jprb
      transmission % odsun_frac_ac      = 0._jprb
      transmission % tau_surf_ac        = 0._jprb
      transmission % tau_surf_acsun     = 0._jprb
      transmission % tau_ref_surf_ac    = 0._jprb
      transmission % tau_ref_surf_acsun = 0._jprb
      transmission % od_frac_t          = 0._jprb
      transmission % odsun_frac_t       = 0._jprb
      transmission % tau_surf_t         = 0._jprb
      transmission % tausun_surf_t      = 0._jprb
      transmission % tau_ref_surf_t     = 0._jprb
      transmission % tausun_ref_surf_t  = 0._jprb
    Else
      transmission % tau_total = 0._jprb      
      transmission % tau_layers = 0._jprb   
    EndIf

  EndIf



  If( asw .eq. 0 ) Then 

    If( calc1 ) Then
      Nullify( transmission % tau_surf )     
      Nullify( transmission % tau_layer )  
      Nullify( transmission % od_layer )    
      Nullify( transmission % od_singlelayer ) 
      Nullify( transmission % odsun_singlelayer )
      Nullify( transmission % tausun_surf )    
      Nullify( transmission % tausun_layer ) 
      Nullify( transmission % od_sfrac )
      Nullify( transmission % odsun_sfrac )
      Nullify( transmission % od_frac_ac )
      Nullify( transmission % odsun_frac_ac )
      Nullify( transmission % tau_surf_ac )
      Nullify( transmission % tau_surf_acsun )
      Nullify( transmission % tau_ref_surf_ac )
      Nullify( transmission % tau_ref_surf_acsun )
      Nullify( transmission % od_frac_t )
      Nullify( transmission % odsun_frac_t )
      Nullify( transmission % tau_surf_t )
      Nullify( transmission % tausun_surf_t )
      Nullify( transmission % tau_ref_surf_t )
      Nullify( transmission % tausun_ref_surf_t )
    Else
      Nullify( transmission % tau_total )      
      Nullify( transmission % tau_layers )   
    EndIf

  EndIf
 
  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION',1_jpim,ZHOOK_HANDLE)

  Return

End Subroutine rttov_alloc_transmission
