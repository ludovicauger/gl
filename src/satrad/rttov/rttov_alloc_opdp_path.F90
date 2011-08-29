!
Subroutine rttov_alloc_opdp_path (errorstatus,opdp_path,nlevels, &
  & nchannels,asw,init,blob)
  ! Description:
  ! allocation/deallocation of a opdp_path structure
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
        & rttov_coef_scatt_ir , &
        & opdp_path_Type,         &
        & blob_type

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nlevels
  Integer(Kind=jpim), Intent(in) :: nchannels
  Type( opdp_path_Type ), Intent (inout)     :: opdp_path
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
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
  Character (len=22) :: NameOfRoutine = 'rttov_alloc_opdp_path'
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  Logical :: addclouds1
  Logical :: addaerosl1
  Logical :: init1

  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_OPDP_PATH',0_jpim,ZHOOK_HANDLE)

  init1 = .false.
  If( Present( init ) ) init1 = init

  

  alloc_status(:) = 0
  errorstatus = errorstatus_success



  If( asw .eq. 1 ) Then
    Nullify( opdp_path%atm_layer )
    Nullify( opdp_path%sun_layer )
  EndIf


  If( Present( blob ) .and. ( asw .eq. 1 ) ) Then
  
#include "nullify_blob.h"
  
    Allocate( blob%rlhv( nlevels, nchannels, 2 ), stat = alloc_status(1) )

    opdp_path%atm_layer => blob%rlhv( :, :, 1 )
    opdp_path%sun_layer => blob%rlhv( :, :, 2 )

    
    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem allocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_OPDP_PATH',1_jpim,ZHOOK_HANDLE)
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
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_OPDP_PATH',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
    
    
  EndIf
  
  
  
  If( ( .not. Present( blob ) ) .and. ( asw .eq. 1 ) ) Then

    Allocate( opdp_path%atm_layer( nlevels, nchannels ), stat = alloc_status(1) )
    Allocate( opdp_path%sun_layer( nlevels, nchannels ), stat = alloc_status(2) )

    If( any(alloc_status /= 0) ) then
       errorstatus = errorstatus_fatal
       Write( errMessage, '( "mem allocation error")' )
       Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
       IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_OPDP_PATH',1_jpim,ZHOOK_HANDLE)
       Return
    End If
       
  EndIf    

 
  
  If( ( .not. Present( blob ) ) .and. ( asw .eq. 0 ) ) Then
    
    DeAllocate( opdp_path%atm_layer, stat = alloc_status(1) )
    DeAllocate( opdp_path%sun_layer, stat = alloc_status(2) )

   
    If( any(alloc_status /= 0) ) then
       errorstatus = errorstatus_fatal
       Write( errMessage, '( "mem deallocation error")' )
       Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
       IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_OPDP_PATH',1_jpim,ZHOOK_HANDLE)
       Return
    End If
  EndIf
 
 


  If( init1 .and. ( asw .eq. 1 ) ) Then
    opdp_path%atm_layer = 0._jprb
    opdp_path%sun_layer = 0._jprb
  EndIf

  If( asw .eq. 0 ) Then 
    Nullify( opdp_path%atm_layer )
    Nullify( opdp_path%sun_layer )
  EndIf
 
  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_OPDP_PATH',1_jpim,ZHOOK_HANDLE)

  Return

End Subroutine rttov_alloc_opdp_path
