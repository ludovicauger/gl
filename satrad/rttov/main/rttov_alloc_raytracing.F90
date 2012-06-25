!
Subroutine rttov_alloc_raytracing (errorstatus,nraytracings,raytracings,nlevels, &
  & asw,init,blob)
  ! Description:
  ! allocation/deallocation of a raytracing structure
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
        & raytracing_Type,      &
        & blob_type

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nraytracings          
  Integer(Kind=jpim), Intent(in) :: nlevels              
  Type( raytracing_Type ), Intent (inout)     :: raytracings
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
  Character (len=22) :: NameOfRoutine = 'rttov_alloc_raytracing'
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  Logical :: init1

  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAYTRACING',0_jpim,ZHOOK_HANDLE)

  init1 = .false.
  If( Present( init ) ) init1 = init
  If( .not. Present( blob ) ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "blob argument is mandatory")' )
    Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
    IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAYTRACING',1_jpim,ZHOOK_HANDLE)
    Return
  EndIf
  

  alloc_status(:) = 0
  errorstatus = errorstatus_success
  !  Allocate section


  If( asw .eq. 1 ) Then

     Nullify( raytracings % LTICK    )
     Nullify( raytracings % HGPL     )
     Nullify( raytracings % DAIR     )
     Nullify( raytracings % DMAIR    )
     Nullify( raytracings % R        )
     Nullify( raytracings % RATOESUN )
     Nullify( raytracings % RATOESAT )
     Nullify( raytracings % ZASUN    )
     Nullify( raytracings % ZASAT    )
     Nullify( raytracings % INT      )
     Nullify( raytracings % HL       )
     Nullify( raytracings % PPW      )
     Nullify( raytracings % DISPCO2  )
     Nullify( raytracings % PATHSAT  )
     Nullify( raytracings % PATHSUN  )
     Nullify( raytracings % PATHEFF  )

  EndIf


  If( Present( blob ) .and. ( asw .eq. 1 ) ) Then
  
#include "nullify_blob.h"
  
    Allocate( blob%rlp1vr( nlevels + 1, 1, nraytracings ), stat = alloc_status(1) )
    Allocate( blob%rlvr( nlevels, 15, nraytracings ), stat = alloc_status(2) )
    blob%rlp1vr=0.0_JPRB
    blob%rlvr=0.0_JPRB

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem allocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAYTRACING',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf

    raytracings % HGPL     => blob%rlp1vr(:,1,:)
    raytracings % DAIR     => blob%rlvr(:,1,:)
    raytracings % DMAIR    => blob%rlvr(:,2,:)
    raytracings % R        => blob%rlvr(:,3,:)
    raytracings % RATOESUN => blob%rlvr(:,4,:)
    raytracings % RATOESAT => blob%rlvr(:,5,:)
    raytracings % ZASUN    => blob%rlvr(:,6,:)
    raytracings % ZASAT    => blob%rlvr(:,7,:)
    raytracings % INT      => blob%rlvr(:,8,:)
    raytracings % HL       => blob%rlvr(:,9,:)
    raytracings % PPW      => blob%rlvr(:,10,:)
    raytracings % DISPCO2  => blob%rlvr(:,11,:)
    raytracings % PATHSAT  => blob%rlvr(:,12,:)
    raytracings % PATHSUN  => blob%rlvr(:,13,:)
    raytracings % PATHEFF  => blob%rlvr(:,14,:)
    raytracings % LTICK    => blob%rlvr(:,15,:)
    
  EndIf 
   
  If( Present( blob ) .and. ( asw .eq. 0 ) ) Then
   
    
#include "deallocate_blob.h"    
#include "nullify_blob.h"

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem deallocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAYTRACING',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
    
    
  EndIf
  
  
  
 


  If( asw .eq. 0 ) Then

    Nullify( raytracings % LTICK    )
    Nullify( raytracings % HGPL     )
    Nullify( raytracings % DAIR     )
    Nullify( raytracings % DMAIR    )
    Nullify( raytracings % R        )
    Nullify( raytracings % RATOESUN )
    Nullify( raytracings % RATOESAT )
    Nullify( raytracings % ZASUN    )
    Nullify( raytracings % ZASAT    )
    Nullify( raytracings % INT      )
    Nullify( raytracings % HL       )
    Nullify( raytracings % PPW      )
    Nullify( raytracings % DISPCO2  )
    Nullify( raytracings % PATHSAT  )
    Nullify( raytracings % PATHSUN  )
    Nullify( raytracings % PATHEFF  )

  EndIf

  If( init1 .and. ( asw .eq. 1 ) ) Then 

    raytracings % LTICK    = 0._jprb
    raytracings % HGPL     = 0._jprb
    raytracings % DAIR     = 0._jprb
    raytracings % DMAIR    = 0._jprb
    raytracings % R        = 0._jprb
    raytracings % RATOESUN = 0._jprb
    raytracings % RATOESAT = 0._jprb
    raytracings % ZASUN    = 0._jprb
    raytracings % ZASAT    = 0._jprb
    raytracings % INT      = 0._jprb
    raytracings % HL       = 0._jprb
    raytracings % PPW      = 0._jprb
    raytracings % DISPCO2  = 0._jprb
    raytracings % PATHSAT  = 0._jprb
    raytracings % PATHSUN  = 0._jprb
    raytracings % PATHEFF  = 0._jprb


  EndIf
 
  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAYTRACING',1_jpim,ZHOOK_HANDLE)

  Return

End Subroutine rttov_alloc_raytracing
