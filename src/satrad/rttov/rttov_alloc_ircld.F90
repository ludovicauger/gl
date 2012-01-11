!
Subroutine rttov_alloc_ircld( errorstatus,nircld,irclds,nlevels,asw,&
  addaerosl,addclouds,init,blob)
  ! Description:
  ! allocation/deallocation of a ircld structure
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
        & ircld_Type,     &
        & blob_type

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out)   :: errorstatus      ! return code
  Integer(Kind=jpim), Intent(in) :: nircld               ! 
  Integer(Kind=jpim), Intent(in) :: nlevels              ! number of levels
  Type( ircld_Type ), Intent (inout)     :: irclds
  Integer(Kind=jpim), Intent(in) :: asw ! 1=allocate, 0=deallocate
  Logical, Intent(in), optional :: addclouds
  Logical, Intent(in), optional :: addaerosl
  Logical, Intent(in), optional :: init
  Type(blob_type) , Intent(inout), Optional :: blob


!INTF

#include "rttov_errorreport.h"


  ! Local Arrays and Scalars:
  Integer(Kind=jpim), Parameter :: n_ios = 100
  Integer(Kind=jpim)            :: alloc_status(n_ios)
  Integer(Kind=jpim)            :: iaer , icld
  Integer(Kind=jpim)            :: ios
  Character (len=80) :: errMessage
  Character (len=18) :: NameOfRoutine = 'rttov_alloc_ircld'
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  Logical :: addclouds1
  Logical :: addaerosl1
  Logical :: init1
  Integer(Kind=jpim) :: nvars, ivars
  

  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_IRCLD',0_jpim,ZHOOK_HANDLE)

  addclouds1 = .false.
  addaerosl1 = .false.
  init1 = .false.
  If( Present( addclouds ) ) addclouds1 = addclouds
  If( Present( addaerosl ) ) addaerosl1 = addaerosl
  If( Present( init ) ) init1 = init

  alloc_status(:) = 0
  errorstatus = errorstatus_success

  If( asw .eq. 1 ) Then
    Nullify( irclds % tave      )
    Nullify( irclds % wmixave   )
    Nullify( irclds % xpresave  )
    Nullify( irclds % esw       )
    Nullify( irclds % esi       )
    Nullify( irclds % ppv       )
    Nullify( irclds % icldarr   )
    Nullify( irclds % xstrref2  )
    Nullify( irclds % cldtyp    )
    Nullify( irclds % xstr      )
    Nullify( irclds % xstrminref)
    Nullify( irclds % xstrref   )
    Nullify( irclds % cldcfr    )
    Nullify( irclds % maxcov    )
    Nullify( irclds % xstrmax   )
    Nullify( irclds % xstrmin   )
    Nullify( irclds % a         )
    Nullify( irclds % ntotref   )
    Nullify( irclds % indexstr  )
    Nullify( irclds % icount1ref)
    Nullify( irclds % iloopin   )
    Nullify( irclds % flag      )
    Nullify( irclds % iflag     )


    Nullify( irclds % nstream    )
    Nullify( irclds % nstreamref )
    Nullify( irclds % iloop      )
    Nullify( irclds % icount     )
    Nullify( irclds % icounstr   )
    Nullify( irclds % icount1    )
    Nullify( irclds % xstrclr    )
  EndIf




  If( Present( blob ) .and. ( asw .eq. 1 ) ) Then

#include "nullify_blob.h"


    nvars = 0_jpim

    If( addaerosl1 ) &
      nvars = nvars + 6_jpim
    If( addclouds1 ) &
      nvars = nvars + 9_jpim
    
    If( nvars > 0_jpim ) &
      Allocate( blob%rlvi( nlevels, nvars, nircld ), stat = alloc_status(1) )

    If( addclouds1 ) Then
      Allocate( blob%rllvi( nlevels, nlevels, 2, nircld ), stat = alloc_status(2) )
      Allocate( blob%illvi( nlevels, nlevels, 1, nircld ), stat = alloc_status(3) )
      Allocate( blob%ilvi( nlevels, 5, nircld ), stat = alloc_status(4) )
      Allocate( blob%llvi( nlevels, 1, nircld ), stat = alloc_status(5) )
    EndIf
    
    Allocate( blob%ivi( 6, nircld ), stat = alloc_status(6) )
    Allocate( blob%rvi( 1, nircld ), stat = alloc_status(7) )
    
    irclds % nstream    => blob%ivi( 1, : )
    irclds % nstreamref => blob%ivi( 2, : )
    irclds % iloop      => blob%ivi( 3, : )
    irclds % icount     => blob%ivi( 4, : )
    irclds % icounstr   => blob%ivi( 5, : )
    irclds % icount1    => blob%ivi( 6, : )
    irclds % xstrclr    => blob%rvi( 1, : )
    

    If( any(alloc_status /= 0) ) then
       errorstatus = errorstatus_fatal
       Write( errMessage, '( "mem allocation error")' )
       Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
       IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_IRCLD',1_jpim,ZHOOK_HANDLE)
       Return
    End If

    
    ivars = 1_jpim
    
    If( addaerosl1 ) Then
      irclds % tave       => blob%rlvi( :, ivars + 0, : )
      irclds % wmixave    => blob%rlvi( :, ivars + 1, : )
      irclds % xpresave   => blob%rlvi( :, ivars + 2, : )
      irclds % esw        => blob%rlvi( :, ivars + 3, : )
      irclds % esi        => blob%rlvi( :, ivars + 4, : )
      irclds % ppv        => blob%rlvi( :, ivars + 5, : )
      ivars = ivars + 6
    EndIf
    
    If( addclouds1 ) Then
      irclds % xstrref1   => blob%rllvi( :, :, 1, : )
      irclds % xstrref2   => blob%rllvi( :, :, 2, : )

      irclds % icldarr    => blob%illvi( :, :, 1, : )

      irclds % xstr       => blob%rlvi( :, ivars +  0, : )
      irclds % xstrminref => blob%rlvi( :, ivars +  1, : )
      irclds % xstrref    => blob%rlvi( :, ivars +  2, : )
      irclds % cldcfr     => blob%rlvi( :, ivars +  3, : )
      irclds % maxcov     => blob%rlvi( :, ivars +  4, : )
      irclds % xstrmax    => blob%rlvi( :, ivars +  5, : )
      irclds % xstrmin    => blob%rlvi( :, ivars +  6, : )
      irclds % a          => blob%rlvi( :, ivars +  7, : )
      irclds % ntotref    => blob%rlvi( :, ivars +  8, : )

      irclds % cldtyp     => blob%ilvi( :, 1, : )
      irclds % indexstr   => blob%ilvi( :, 2, : )
      irclds % icount1ref => blob%ilvi( :, 3, : )
      irclds % iloopin    => blob%ilvi( :, 4, : )
      irclds % iflag      => blob%ilvi( :, 5, : )

      irclds % flag       => blob%llvi( :, 1, : )
      ivars = ivars + 15
    EndIf

    irclds % NSTREAM = 0_jpim
    irclds % XSTRCLR = 1._jprb
  
  EndIf


  If( Present( blob ) .and. ( asw .eq. 0 ) ) Then
  
#include "deallocate_blob.h"    
#include "nullify_blob.h"

    If( any( alloc_status .ne. 0 ) ) Then
      errorstatus = errorstatus_fatal
      Write( errMessage, '( "mem deallocation error")' )
      Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
      IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_PROF',1_jpim,ZHOOK_HANDLE)
      Return
    EndIf
  
  EndIf


  If( ( .not. Present( blob ) ) .and. ( asw .eq. 1 ) ) Then
    !


     If( addaerosl1 ) Then
       Allocate( irclds % tave      (nlevels,nircld),stat= alloc_status(1))
       Allocate( irclds % wmixave   (nlevels,nircld),stat= alloc_status(2))
       Allocate( irclds % xpresave  (nlevels,nircld),stat= alloc_status(3))
       Allocate( irclds % esw       (nlevels,nircld),stat= alloc_status(4))
       Allocate( irclds % esi       (nlevels,nircld),stat= alloc_status(5))
       Allocate( irclds % ppv       (nlevels,nircld),stat= alloc_status(6))
     EndIf
     
     If( addclouds1 ) Then
       Allocate( irclds % icldarr   (nlevels,nlevels,nircld),stat= alloc_status(7))
       Allocate( irclds % xstrref1  (nlevels,nlevels,nircld),stat= alloc_status(8))
       Allocate( irclds % xstrref2  (nlevels,nlevels,nircld),stat= alloc_status(9))
       Allocate( irclds % cldtyp    (nlevels,nircld),stat= alloc_status(10))
       Allocate( irclds % xstr      (nlevels,nircld),stat= alloc_status(11))
       Allocate( irclds % xstrminref(nlevels,nircld),stat= alloc_status(12))
       Allocate( irclds % xstrref   (nlevels,nircld),stat= alloc_status(13))
       Allocate( irclds % cldcfr    (nlevels,nircld),stat= alloc_status(14))
       Allocate( irclds % maxcov    (nlevels,nircld),stat= alloc_status(15))
       Allocate( irclds % xstrmax   (nlevels,nircld),stat= alloc_status(16))
       Allocate( irclds % xstrmin   (nlevels,nircld),stat= alloc_status(17))
       Allocate( irclds % a         (nlevels,nircld),stat= alloc_status(18))
       Allocate( irclds % ntotref   (nlevels,nircld),stat= alloc_status(19))
       Allocate( irclds % indexstr  (nlevels,nircld),stat= alloc_status(20))
       Allocate( irclds % icount1ref(nlevels,nircld),stat= alloc_status(21))
       Allocate( irclds % iloopin   (nlevels,nircld),stat= alloc_status(22))
       Allocate( irclds % flag      (nlevels,nircld),stat= alloc_status(23))
       Allocate( irclds % iflag     (nlevels,nircld),stat= alloc_status(24))
     EndIf

     Allocate( irclds % nstream   ( nircld ),stat= alloc_status(25))
     Allocate( irclds % nstreamref( nircld ),stat= alloc_status(26))
     Allocate( irclds % iloop     ( nircld ),stat= alloc_status(27))
     Allocate( irclds % icount    ( nircld ),stat= alloc_status(28))
     Allocate( irclds % icounstr  ( nircld ),stat= alloc_status(29))
     Allocate( irclds % icount1   ( nircld ),stat= alloc_status(30))
     Allocate( irclds % xstrclr   ( nircld ),stat= alloc_status(31))

     irclds % NSTREAM = 0_jpim
     irclds % XSTRCLR = 1._jprb
     
     If( any(alloc_status /= 0) ) then
        errorstatus = errorstatus_fatal
        Write( errMessage, '( "mem allocation error")' )
        Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
        IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_IRCLD',1_jpim,ZHOOK_HANDLE)
        Return
     End If
 
  EndIf
 
 
 If( ( .not. Present( blob ) ) .and. ( asw .eq. 0 ) ) Then
 

   If( Associated( irclds % tave ) ) &
     Deallocate( irclds % tave,stat= alloc_status(1) )
   If( Associated( irclds % wmixave ) ) &
     Deallocate( irclds % wmixave,stat= alloc_status(2) )
   If( Associated( irclds % xpresave ) ) &
     Deallocate( irclds % xpresave,stat= alloc_status(3) )
   If( Associated( irclds % esw ) ) &
     Deallocate( irclds % esw,stat= alloc_status(4) )
   If( Associated( irclds % esi ) ) &
     Deallocate( irclds % esi, stat= alloc_status(5) )
   If( Associated( irclds % ppv ) ) &
     Deallocate( irclds % ppv, stat= alloc_status(5) )
   If( Associated( irclds % icldarr ) ) &
     Deallocate( irclds % icldarr, stat= alloc_status(7) )
   If( Associated( irclds % xstrref2 ) ) &
     Deallocate( irclds % xstrref2  ,stat= alloc_status(8))
   If( Associated( irclds % cldtyp ) ) &
     Deallocate( irclds % cldtyp    ,stat= alloc_status(9))
   If( Associated( irclds % xstr ) ) &
     Deallocate( irclds % xstr      ,stat= alloc_status(10))
   If( Associated( irclds % xstrminref ) ) &
     Deallocate( irclds % xstrminref,stat= alloc_status(11))
   If( Associated( irclds % xstrref ) ) &
     Deallocate( irclds % xstrref   ,stat= alloc_status(12))
   If( Associated( irclds % cldcfr ) ) &
     Deallocate( irclds % cldcfr    ,stat= alloc_status(13))
   If( Associated( irclds % maxcov ) ) &
     Deallocate( irclds % maxcov    ,stat= alloc_status(14))
   If( Associated( irclds % xstrmax ) ) &
     Deallocate( irclds % xstrmax   ,stat= alloc_status(15))
   If( Associated( irclds % xstrmin ) ) &
     Deallocate( irclds % xstrmin   ,stat= alloc_status(16))
   If( Associated( irclds % a ) ) &
     Deallocate( irclds % a         ,stat= alloc_status(17))
   If( Associated( irclds % ntotref ) ) &
     Deallocate( irclds % ntotref   ,stat= alloc_status(18))
   If( Associated( irclds % indexstr ) ) &
     Deallocate( irclds % indexstr  ,stat= alloc_status(19))
   If( Associated( irclds % icount1ref ) ) &
     Deallocate( irclds % icount1ref,stat= alloc_status(20))
   If( Associated( irclds % iloopin ) ) &
     Deallocate( irclds % iloopin   ,stat= alloc_status(21))
   If( Associated( irclds % flag ) ) &
     Deallocate( irclds % flag      ,stat= alloc_status(22))
   If( Associated( irclds % iflag ) ) &
     Deallocate( irclds % iflag     ,stat= alloc_status(23))

   Deallocate( irclds % nstream    )
   Deallocate( irclds % nstreamref )
   Deallocate( irclds % iloop      )
   Deallocate( irclds % icount     )
   Deallocate( irclds % icounstr   )
   Deallocate( irclds % icount1    )
   Deallocate( irclds % xstrclr    )

   If( any(alloc_status /= 0) ) then
       errorstatus = errorstatus_fatal
       Write( errMessage, '( "mem deallocation error")' )
       Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
       IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_IRCLD',1_jpim,ZHOOK_HANDLE)
       Return
   End If


!
  EndIf



  If( init1 .and. ( asw .eq. 1 ) ) Then
    irclds % nstream    = 0_jpim
    irclds % nstreamref = 0_jpim
    irclds % iloop      = 0_jpim
    irclds % icount     = 0_jpim
    irclds % icounstr   = 0_jpim
    irclds % icount1    = 0_jpim
    irclds % xstrclr    = 0._jprb
   
    If( Associated( irclds % icldarr ) ) & 
      irclds % icldarr   = 0_jpim
    If( Associated( irclds % xstrref1 ) ) &
      irclds % xstrref1  = 0._jprb
    If( Associated( irclds % xstrref2 ) ) &
      irclds % xstrref2  = 0._jprb
    If( Associated( irclds % cldtyp ) ) &
      irclds % cldtyp    = 0_jpim
    If( Associated( irclds % indexstr ) ) &
      irclds % indexstr  = 0_jpim
    If( Associated( irclds % icount1ref ) ) &
      irclds % icount1ref= 0_jpim
    If( Associated( irclds % iloopin ) ) &
      irclds % iloopin   = 0_jpim
    If( Associated( irclds % iflag ) ) &
      irclds % iflag     = 0_jpim
    If( Associated( irclds % xstr ) ) &
      irclds % xstr      = 0._jprb
    If( Associated( irclds % xstrminref ) ) &
      irclds % xstrminref= 0._jprb
    If( Associated( irclds % xstrref ) ) &
      irclds % xstrref   = 0._jprb
    If( Associated( irclds % cldcfr ) ) &
      irclds % cldcfr    = 0._jprb
    If( Associated( irclds % maxcov ) ) &
      irclds % maxcov    = 0._jprb
    If( Associated( irclds % xstrmax ) ) &
      irclds % xstrmax   = 0._jprb
    If( Associated( irclds % xstrmin ) ) &
      irclds % xstrmin   = 0._jprb
    If( Associated( irclds % a ) ) &
      irclds % a         = 0._jprb
    If( Associated( irclds % ntotref ) ) &
      irclds % ntotref   = 0._jprb
    If( Associated( irclds % tave ) ) &
      irclds % tave      = 0._jprb
    If( Associated( irclds % wmixave ) ) &
      irclds % wmixave   = 0._jprb
    If( Associated( irclds % xpresave ) ) &
      irclds % xpresave  = 0._jprb
    If( Associated( irclds % ppv ) ) &
      irclds % ppv       = 0._jprb
    If( Associated( irclds % esw ) ) &
      irclds % esw       = 0._jprb
    If( Associated( irclds % esi ) ) &
      irclds % esi       = 0._jprb
    If( Associated( irclds % flag ) ) &
      irclds % flag      = .false.
  EndIf


  If( asw .eq. 0 ) Then
    Nullify( irclds % tave      )
    Nullify( irclds % wmixave   )
    Nullify( irclds % xpresave  )
    Nullify( irclds % esw       )
    Nullify( irclds % esi       )
    Nullify( irclds % ppv       )
    Nullify( irclds % icldarr   )
    Nullify( irclds % xstrref2  )
    Nullify( irclds % cldtyp    )
    Nullify( irclds % xstr      )
    Nullify( irclds % xstrminref)
    Nullify( irclds % xstrref   )
    Nullify( irclds % cldcfr    )
    Nullify( irclds % maxcov    )
    Nullify( irclds % xstrmax   )
    Nullify( irclds % xstrmin   )
    Nullify( irclds % a         )
    Nullify( irclds % ntotref   )
    Nullify( irclds % indexstr  )
    Nullify( irclds % icount1ref)
    Nullify( irclds % iloopin   )
    Nullify( irclds % flag      )
    Nullify( irclds % iflag     )
    
    Nullify( irclds % nstream    )
    Nullify( irclds % nstreamref )
    Nullify( irclds % iloop      )
    Nullify( irclds % icount     )
    Nullify( irclds % icounstr   )
    Nullify( irclds % icount1    )
    Nullify( irclds % xstrclr    )
  EndIf

 
  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_IRCLD',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_alloc_ircld
