!
Subroutine rttov_alloc_trans_scatt_ir( errorstatus,transmission_scatt_ir,nchannels, &
   nlevels,asw,nstreams,stream,init,blob)
  ! Description:
  ! allocation/deallocation of a  transmission_scatt_ir structure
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
  !  1.0       22/20/2002  Creation 
  !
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
  Use rttov_types, Only : &
        & transmission_scatt_ir_Type, &
        & blob_type

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nlevels              ! number of levels
  Integer(Kind=jpim), Intent(in) :: nchannels            
  Type( transmission_scatt_ir_Type ), Intent (inout)  :: transmission_scatt_ir
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Integer(Kind=jpim), Intent(in), Optional :: nstreams
  Logical, Intent(in), Optional :: stream
  Logical, Intent(in), Optional :: init
  Type(blob_type), Intent(inout), Optional :: blob

!INTF

#include "rttov_errorreport.h"


  ! Local Arrays and Scalars:
  Integer(Kind=jpim), Parameter :: n_ios = 100
  Integer(Kind=jpim)            :: alloc_status(n_ios)
  Integer(Kind=jpim)            :: iaer , icld
  Integer(Kind=jpim)            :: ios
  Integer(Kind=jpim)            :: j
  Character (len=80) :: errMessage
  Character (len=26) :: NameOfRoutine = 'rttov_alloc_trans_scatt_ir'
  Logical :: init1, stream1
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION_SCATT_IR',0_jpim,ZHOOK_HANDLE)

  init1 = .false.
  stream1 = .false.
  If( Present( init ) ) init1 = init
  If( Present( stream ) ) stream1 = stream

  If( stream1 .and. ( .not. Present( nstreams ) ) ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "nstreams argument missing")' )
    Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
    IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANS_SCATT_IR',1_jpim,ZHOOK_HANDLE)
    Return
  End If

  alloc_status(:) = 0
  errorstatus = errorstatus_success
  
  If( Present( blob ) ) Then
    errorstatus = errorstatus_fatal
    Write( errMessage, '( "blob allocation impossible")' )
    Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
    IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION_SCATT_IR',1_jpim,ZHOOK_HANDLE)
    Return
  EndIf




  If( asw .eq. 1 ) Then
  
    Nullify(transmission_scatt_ir%OPDPAAER     )
    Nullify(transmission_scatt_ir%OPDPSAER     )
    Nullify(transmission_scatt_ir%GPARAERA     )
    Nullify(transmission_scatt_ir%PHASINTUPREF )
    Nullify(transmission_scatt_ir%PHASINTDOREF )
    Nullify(transmission_scatt_ir%AZPHAERUP    )
    Nullify(transmission_scatt_ir%AZPHAERDO    )
    Nullify(transmission_scatt_ir%GPARAER      )
    Nullify(transmission_scatt_ir%AZPHAERUPA   )
    Nullify(transmission_scatt_ir%AZPHAERDOA   )
    Nullify(transmission_scatt_ir%OPDPAERLA    )
    Nullify(transmission_scatt_ir%AZPHUP       )
    Nullify(transmission_scatt_ir%AZPHDO       )
    Nullify(transmission_scatt_ir%OPDPA        )
    Nullify(transmission_scatt_ir%OPDPS        )
    Nullify(transmission_scatt_ir%GPAR         )
    Nullify(transmission_scatt_ir%OPDPCLDLA    )
    Nullify(transmission_scatt_ir%AZPHACUP   )
    Nullify(transmission_scatt_ir%AZPHACDO   )
    Nullify(transmission_scatt_ir%BCKSP      )
    Nullify(transmission_scatt_ir%OPDPABS    )
    Nullify(transmission_scatt_ir%OPDPSCA    )
    Nullify(transmission_scatt_ir%OPDPEXT    )
    Nullify(transmission_scatt_ir%OPDPACLSUN )
    Nullify(transmission_scatt_ir%OPDPACSUN  )
    Nullify(transmission_scatt_ir%OPDPACL    )
    Nullify(transmission_scatt_ir%OPDPAC     )
    Nullify(transmission_scatt_ir%SSA        )
  
  EndIf


  If( Present( blob ) .and. ( asw .eq. 1 ) ) Then

#include "nullify_blob.h"

    If( stream1 ) Then
      Allocate( blob%rshlv( 0:nstreams, nchannels, nlevels, 11 ), stat = alloc_status(1) )


      If( any(alloc_status /= 0) ) then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "mem allocation error")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION_SCATT_IR',1_jpim,ZHOOK_HANDLE)
        Return
      End If

      transmission_scatt_ir%AZPHACUP   => blob%rshlv( :, :, :,  1 )
      transmission_scatt_ir%AZPHACDO   => blob%rshlv( :, :, :,  2 )
      transmission_scatt_ir%BCKSP      => blob%rshlv( :, :, :,  3 )
      transmission_scatt_ir%OPDPABS    => blob%rshlv( :, :, :,  4 )
      transmission_scatt_ir%OPDPSCA    => blob%rshlv( :, :, :,  5 )
      transmission_scatt_ir%OPDPEXT    => blob%rshlv( :, :, :,  6 )
      transmission_scatt_ir%OPDPACLSUN => blob%rshlv( :, :, :,  7 )
      transmission_scatt_ir%OPDPACSUN  => blob%rshlv( :, :, :,  8 )
      transmission_scatt_ir%OPDPACL    => blob%rshlv( :, :, :,  9 )
      transmission_scatt_ir%OPDPAC     => blob%rshlv( :, :, :, 10 )
      transmission_scatt_ir%SSA        => blob%rshlv( :, :, :, 11 )
    
    Else
      Allocate( blob%rhlv( nchannels, nlevels, 15 ), stat = alloc_status(1) )
      Allocate( blob%rhlxv( nchannels, nlevels, 11, 2 ), stat = alloc_status(2) )

      If( any(alloc_status /= 0) ) then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "mem allocation error")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANS_SCATT_IR',1_jpim,ZHOOK_HANDLE)
        Return
      End If

      transmission_scatt_ir%OPDPAAER     => blob%rhlv( :, :,  1 )
      transmission_scatt_ir%OPDPSAER     => blob%rhlv( :, :,  2 )
      transmission_scatt_ir%GPARAERA     => blob%rhlv( :, :,  3 )
      transmission_scatt_ir%PHASINTUPREF => blob%rhlxv( :, :, :, 1 )
      transmission_scatt_ir%PHASINTDOREF => blob%rhlxv( :, :, :, 2 )
      transmission_scatt_ir%AZPHAERUP    => blob%rhlv( :, :,  4 )
      transmission_scatt_ir%AZPHAERDO    => blob%rhlv( :, :,  5 )
      transmission_scatt_ir%GPARAER      => blob%rhlv( :, :,  6 )
      transmission_scatt_ir%AZPHAERUPA   => blob%rhlv( :, :,  7 )
      transmission_scatt_ir%AZPHAERDOA   => blob%rhlv( :, :,  8 )
      transmission_scatt_ir%OPDPAERLA    => blob%rhlv( :, :,  9 )
      transmission_scatt_ir%AZPHUP       => blob%rhlv( :, :, 10 )
      transmission_scatt_ir%AZPHDO       => blob%rhlv( :, :, 11 )
      transmission_scatt_ir%OPDPA        => blob%rhlv( :, :, 12 )
      transmission_scatt_ir%OPDPS        => blob%rhlv( :, :, 13 )
      transmission_scatt_ir%GPAR         => blob%rhlv( :, :, 14 )
      transmission_scatt_ir%OPDPCLDLA    => blob%rhlv( :, :, 15 )
    
    
    EndIf
    
  
  EndIf
  
  If( Present( blob ) .and. ( asw .eq. 0 ) )Then
  
#include "deallocate_blob.h"    
#include "nullify_blob.h"

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem deallocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANS_SCATT_IR',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
  
  EndIf



  If( ( .not. Present( blob ) ) .and. ( asw .eq. 1 ) ) Then

    If( stream1 ) Then
      Allocate(transmission_scatt_ir%AZPHACUP   (0:nstreams,nchannels,nlevels),stat= alloc_status(1))
      Allocate(transmission_scatt_ir%AZPHACDO   (0:nstreams,nchannels,nlevels),stat= alloc_status(2))
      Allocate(transmission_scatt_ir%BCKSP      (0:nstreams,nchannels,nlevels),stat= alloc_status(3))
      Allocate(transmission_scatt_ir%OPDPABS    (0:nstreams,nchannels,nlevels),stat= alloc_status(4))
      Allocate(transmission_scatt_ir%OPDPSCA    (0:nstreams,nchannels,nlevels),stat= alloc_status(5))
      Allocate(transmission_scatt_ir%OPDPEXT    (0:nstreams,nchannels,nlevels),stat= alloc_status(6))
      Allocate(transmission_scatt_ir%OPDPACLSUN (0:nstreams,nchannels,nlevels),stat= alloc_status(7))
      Allocate(transmission_scatt_ir%OPDPACSUN  (0:nstreams,nchannels,nlevels),stat= alloc_status(8))
      Allocate(transmission_scatt_ir%OPDPACL    (0:nstreams,nchannels,nlevels),stat= alloc_status(9))
      Allocate(transmission_scatt_ir%OPDPAC     (0:nstreams,nchannels,nlevels),stat= alloc_status(10))
      Allocate(transmission_scatt_ir%SSA        (0:nstreams,nchannels,nlevels),stat= alloc_status(11))

      If( any(alloc_status /= 0) ) then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "mem allocation error")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANSMISSION_SCATT_IR',1_jpim,ZHOOK_HANDLE)
        Return
      End If

    
    Else
      Allocate(transmission_scatt_ir%OPDPAAER     (nchannels,nlevels),stat= alloc_status(1))     
      Allocate(transmission_scatt_ir%OPDPSAER     (nchannels,nlevels),stat= alloc_status(2))
      Allocate(transmission_scatt_ir%GPARAERA     (nchannels,nlevels),stat= alloc_status(3))
      Allocate(transmission_scatt_ir%PHASINTUPREF (nchannels,nlevels,11),stat= alloc_status(4))
      Allocate(transmission_scatt_ir%PHASINTDOREF (nchannels,nlevels,11),stat= alloc_status(5))
      Allocate(transmission_scatt_ir%AZPHAERUP    (nchannels,nlevels),stat= alloc_status(6))
      Allocate(transmission_scatt_ir%AZPHAERDO    (nchannels,nlevels),stat= alloc_status(7))
      Allocate(transmission_scatt_ir%GPARAER      (nchannels,nlevels),stat= alloc_status(8))
      Allocate(transmission_scatt_ir%AZPHAERUPA   (nchannels,nlevels),stat= alloc_status(9))
      Allocate(transmission_scatt_ir%AZPHAERDOA   (nchannels,nlevels),stat= alloc_status(10))
      Allocate(transmission_scatt_ir%OPDPAERLA    (nchannels,nlevels),stat= alloc_status(11))
      Allocate(transmission_scatt_ir%AZPHUP       (nchannels,nlevels),stat= alloc_status(12))
      Allocate(transmission_scatt_ir%AZPHDO       (nchannels,nlevels),stat= alloc_status(13))
      Allocate(transmission_scatt_ir%OPDPA        (nchannels,nlevels),stat= alloc_status(14))
      Allocate(transmission_scatt_ir%OPDPS        (nchannels,nlevels),stat= alloc_status(15))
      Allocate(transmission_scatt_ir%GPAR         (nchannels,nlevels),stat= alloc_status(16))
      Allocate(transmission_scatt_ir%OPDPCLDLA    (nchannels,nlevels),stat= alloc_status(17))

      If( any(alloc_status /= 0) ) then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "mem allocation error")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANS_SCATT_IR',1_jpim,ZHOOK_HANDLE)
        Return
      End If


    End If
  EndIf
        

  If( ( .not. Present( blob ) ) .and. ( asw .eq. 0 ) ) Then


    If( Associated( transmission_scatt_ir%OPDPAAER ) ) &
      DeAllocate(transmission_scatt_ir%OPDPAAER     ,stat= alloc_status(1))
    If( Associated( transmission_scatt_ir%OPDPSAER ) ) &
      DeAllocate(transmission_scatt_ir%OPDPSAER     ,stat= alloc_status(2))
    If( Associated( transmission_scatt_ir%GPARAERA ) ) &
      DeAllocate(transmission_scatt_ir%GPARAERA     ,stat= alloc_status(3))
    If( Associated( transmission_scatt_ir%PHASINTUPREF ) ) &
      DeAllocate(transmission_scatt_ir%PHASINTUPREF ,stat= alloc_status(4))
    If( Associated( transmission_scatt_ir%PHASINTDOREF ) ) &
      DeAllocate(transmission_scatt_ir%PHASINTDOREF ,stat= alloc_status(5))
    If( Associated( transmission_scatt_ir%AZPHAERUP ) ) &
      DeAllocate(transmission_scatt_ir%AZPHAERUP    ,stat= alloc_status(6))
    If( Associated( transmission_scatt_ir%AZPHAERDO ) ) &
      DeAllocate(transmission_scatt_ir%AZPHAERDO    ,stat= alloc_status(7))
    If( Associated( transmission_scatt_ir%GPARAER ) ) &
      DeAllocate(transmission_scatt_ir%GPARAER      ,stat= alloc_status(8))
    If( Associated( transmission_scatt_ir%AZPHAERUPA ) ) &
      DeAllocate(transmission_scatt_ir%AZPHAERUPA   ,stat= alloc_status(9))
    If( Associated( transmission_scatt_ir%AZPHAERDOA ) ) &
      DeAllocate(transmission_scatt_ir%AZPHAERDOA   ,stat= alloc_status(10))
    If( Associated( transmission_scatt_ir%OPDPAERLA ) ) &
      DeAllocate(transmission_scatt_ir%OPDPAERLA    ,stat= alloc_status(11))
    If( Associated( transmission_scatt_ir%AZPHUP ) ) &
      DeAllocate(transmission_scatt_ir%AZPHUP       ,stat= alloc_status(12))
    If( Associated( transmission_scatt_ir%AZPHDO ) ) &
      DeAllocate(transmission_scatt_ir%AZPHDO       ,stat= alloc_status(13))
    If( Associated( transmission_scatt_ir%OPDPA ) ) &
      DeAllocate(transmission_scatt_ir%OPDPA        ,stat= alloc_status(14))
    If( Associated( transmission_scatt_ir%OPDPS ) ) &
      DeAllocate(transmission_scatt_ir%OPDPS        ,stat= alloc_status(15))
    If( Associated( transmission_scatt_ir%GPAR ) ) &
      DeAllocate(transmission_scatt_ir%GPAR         ,stat= alloc_status(16))
    If( Associated( transmission_scatt_ir%OPDPCLDLA ) ) &
      DeAllocate(transmission_scatt_ir%OPDPCLDLA    ,stat= alloc_status(17))
    If( Associated( transmission_scatt_ir%AZPHACUP ) ) &
      DeAllocate(transmission_scatt_ir%AZPHACUP     ,stat= alloc_status(18))
    If( Associated( transmission_scatt_ir%AZPHACDO ) ) &
      DeAllocate(transmission_scatt_ir%AZPHACDO     ,stat= alloc_status(19))
    If( Associated( transmission_scatt_ir%BCKSP ) ) &
      DeAllocate(transmission_scatt_ir%BCKSP        ,stat= alloc_status(20))
    If( Associated( transmission_scatt_ir%OPDPABS ) ) &
      DeAllocate(transmission_scatt_ir%OPDPABS      ,stat= alloc_status(21))
    If( Associated( transmission_scatt_ir%OPDPSCA ) ) &
      DeAllocate(transmission_scatt_ir%OPDPSCA      ,stat= alloc_status(22))
    If( Associated( transmission_scatt_ir%OPDPEXT ) ) &
      DeAllocate(transmission_scatt_ir%OPDPEXT      ,stat= alloc_status(23))
    If( Associated( transmission_scatt_ir%OPDPACLSUN ) ) &
      DeAllocate(transmission_scatt_ir%OPDPACLSUN   ,stat= alloc_status(24))
    If( Associated( transmission_scatt_ir%OPDPACSUN ) ) &
      DeAllocate(transmission_scatt_ir%OPDPACSUN    ,stat= alloc_status(25))
    If( Associated( transmission_scatt_ir%OPDPACL ) ) &
      DeAllocate(transmission_scatt_ir%OPDPACL      ,stat= alloc_status(26))
    If( Associated( transmission_scatt_ir%OPDPAC ) ) &
      DeAllocate(transmission_scatt_ir%OPDPAC       ,stat= alloc_status(27))
    If( Associated( transmission_scatt_ir%SSA ) ) &
      DeAllocate(transmission_scatt_ir%SSA          ,stat= alloc_status(28))
    
    Nullify(transmission_scatt_ir%OPDPAAER     )
    Nullify(transmission_scatt_ir%OPDPSAER     )
    Nullify(transmission_scatt_ir%GPARAERA     )
    Nullify(transmission_scatt_ir%PHASINTUPREF )
    Nullify(transmission_scatt_ir%PHASINTDOREF )
    Nullify(transmission_scatt_ir%AZPHAERUP    )
    Nullify(transmission_scatt_ir%AZPHAERDO    )
    Nullify(transmission_scatt_ir%GPARAER      )
    Nullify(transmission_scatt_ir%AZPHAERUPA   )
    Nullify(transmission_scatt_ir%AZPHAERDOA   )
    Nullify(transmission_scatt_ir%OPDPAERLA    )
    Nullify(transmission_scatt_ir%AZPHUP       )
    Nullify(transmission_scatt_ir%AZPHDO       )
    Nullify(transmission_scatt_ir%OPDPA        )
    Nullify(transmission_scatt_ir%OPDPS        )
    Nullify(transmission_scatt_ir%GPAR         )
    Nullify(transmission_scatt_ir%OPDPCLDLA    )
    Nullify(transmission_scatt_ir%AZPHACUP   )
    Nullify(transmission_scatt_ir%AZPHACDO   )
    Nullify(transmission_scatt_ir%BCKSP      )
    Nullify(transmission_scatt_ir%OPDPABS    )
    Nullify(transmission_scatt_ir%OPDPSCA    )
    Nullify(transmission_scatt_ir%OPDPEXT    )
    Nullify(transmission_scatt_ir%OPDPACLSUN )
    Nullify(transmission_scatt_ir%OPDPACSUN  )
    Nullify(transmission_scatt_ir%OPDPACL    )
    Nullify(transmission_scatt_ir%OPDPAC     )
    Nullify(transmission_scatt_ir%SSA        )
      

    If( any(alloc_status /= 0) ) then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem deallocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANS_SCATT_IR',1_jpim,ZHOOK_HANDLE)
      Return
    End If
!
  EndIf
  
  If( init1 .and. ( asw .eq. 1 ) ) Then
  
    If( Associated( transmission_scatt_ir%OPDPAAER ) ) &
      transmission_scatt_ir%OPDPAAER = 0
    If( Associated( transmission_scatt_ir%OPDPSAER ) ) &
      transmission_scatt_ir%OPDPSAER = 0
    If( Associated( transmission_scatt_ir%GPARAERA ) ) &
      transmission_scatt_ir%GPARAERA = 0
    If( Associated( transmission_scatt_ir%PHASINTUPREF ) ) &
      transmission_scatt_ir%PHASINTUPREF = 0
    If( Associated( transmission_scatt_ir%PHASINTDOREF ) ) &
      transmission_scatt_ir%PHASINTDOREF = 0
    If( Associated( transmission_scatt_ir%AZPHAERUP ) ) &
      transmission_scatt_ir%AZPHAERUP = 0
    If( Associated( transmission_scatt_ir%AZPHAERDO ) ) &
      transmission_scatt_ir%AZPHAERDO = 0
    If( Associated( transmission_scatt_ir%GPARAER ) ) &
      transmission_scatt_ir%GPARAER = 0
    If( Associated( transmission_scatt_ir%AZPHAERUPA ) ) &
      transmission_scatt_ir%AZPHAERUPA = 0
    If( Associated( transmission_scatt_ir%AZPHAERDOA ) ) &
      transmission_scatt_ir%AZPHAERDOA = 0
    If( Associated( transmission_scatt_ir%OPDPAERLA ) ) &
      transmission_scatt_ir%OPDPAERLA = 0
    If( Associated( transmission_scatt_ir%AZPHUP ) ) &
      transmission_scatt_ir%AZPHUP = 0
    If( Associated( transmission_scatt_ir%AZPHDO ) ) &
      transmission_scatt_ir%AZPHDO = 0
    If( Associated( transmission_scatt_ir%OPDPA ) ) &
      transmission_scatt_ir%OPDPA = 0
    If( Associated( transmission_scatt_ir%OPDPS ) ) &
      transmission_scatt_ir%OPDPS = 0
    If( Associated( transmission_scatt_ir%GPAR ) ) &
      transmission_scatt_ir%GPAR = 0
    If( Associated( transmission_scatt_ir%OPDPCLDLA ) ) &
      transmission_scatt_ir%OPDPCLDLA = 0
    If( Associated( transmission_scatt_ir%AZPHACUP ) ) &
      transmission_scatt_ir%AZPHACUP = 0
    If( Associated( transmission_scatt_ir%AZPHACDO ) ) &
      transmission_scatt_ir%AZPHACDO = 0
    If( Associated( transmission_scatt_ir%BCKSP ) ) &
      transmission_scatt_ir%BCKSP = 0
    If( Associated( transmission_scatt_ir%OPDPABS ) ) &
      transmission_scatt_ir%OPDPABS = 0
    If( Associated( transmission_scatt_ir%OPDPSCA ) ) &
      transmission_scatt_ir%OPDPSCA = 0
    If( Associated( transmission_scatt_ir%OPDPEXT ) ) &
      transmission_scatt_ir%OPDPEXT = 0
    If( Associated( transmission_scatt_ir%OPDPACLSUN ) ) &
      transmission_scatt_ir%OPDPACLSUN = 0
    If( Associated( transmission_scatt_ir%OPDPACSUN ) ) &
      transmission_scatt_ir%OPDPACSUN = 0
    If( Associated( transmission_scatt_ir%OPDPACL ) ) &
      transmission_scatt_ir%OPDPACL = 0
    If( Associated( transmission_scatt_ir%OPDPAC ) ) &
      transmission_scatt_ir%OPDPAC = 0
    If( Associated( transmission_scatt_ir%SSA ) ) &
      transmission_scatt_ir%SSA = 0
  
  EndIf
  
  
  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_TRANS_SCATT_IR',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_alloc_trans_scatt_ir
