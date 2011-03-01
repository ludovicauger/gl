!
Subroutine rttov_alloc_rad (errorstatus,nchannels,radiance,nlevels,asw)
  ! Description:
  ! allocation/deallocation of a radiance structure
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

  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Parameters:
  Use rttov_const, Only :     &
         & errorstatus_info    ,&
         & errorstatus_success ,&
         & errorstatus_fatal   ,&
         & errorstatus_warning 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  ! Imported Type Definitions:
  Use rttov_types, Only : &
     & radiance_type  

  Use parkind1, Only : jpim     ,jprb
  Implicit None


  ! subroutine arguments
  ! scalar arguments with intent(out):
  Integer(Kind=jpim), Intent (out)   :: errorstatus  ! return code
  Integer(Kind=jpim), Intent(in) :: nchannels        ! number of channels
  Integer(Kind=jpim), Intent(in) :: nlevels          ! number of levels
  Type(radiance_Type), Intent (inout) :: radiance    ! radiances
  Integer(Kind=jpim), Intent(in) :: asw              ! 1=allocate, 0=deallocate

!INTF

#include "rttov_errorreport.h"

  ! Local Arrays and Scalars:
  Integer(Kind=jpim), Parameter :: n_ios = 17
  Integer(Kind=jpim)            :: alloc_status(n_ios)
  Integer(Kind=jpim)            :: ios
  Character (len=80) :: errMessage
  Character (len=18) :: NameOfRoutine = 'rttov_alloc_rad'
  REAL(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAD',0_jpim,ZHOOK_HANDLE)
  alloc_status(:) = 0
  errorstatus = errorstatus_success
!  Allocate section
  If( asw .eq. 1) Then 
     !
     allocate( radiance % clear    ( nchannels ) ,stat= alloc_status(1))
     allocate( radiance % cloudy   ( nchannels ) ,stat= alloc_status(2))
     allocate( radiance % total    ( nchannels ) ,stat= alloc_status(3))
     allocate( radiance % bt       ( nchannels ) ,stat= alloc_status(4))
     allocate( radiance % bt_clear ( nchannels ) ,stat= alloc_status(5))
     allocate( radiance % upclear  ( nchannels ) ,stat= alloc_status(6))
     allocate( radiance % dnclear  ( nchannels ) ,stat=alloc_status(7))
     allocate( radiance % reflclear( nchannels ) ,stat= alloc_status(8))
     allocate( radiance % overcast ( nlevels, nchannels ) ,stat= alloc_status(9))
     allocate( radiance % up ( nlevels, nchannels ) ,stat= alloc_status(10))
     allocate( radiance % down ( nlevels, nchannels ) ,stat= alloc_status(11))
     allocate( radiance % surf ( nlevels, nchannels ) ,stat= alloc_status(12))
     allocate( radiance % satemiss (nchannels ) ,stat= alloc_status(13))
     allocate( radiance % modemiss (nchannels ) ,stat= alloc_status(14))
     allocate( radiance % traemiss (nchannels ) ,stat= alloc_status(15))
     allocate( radiance % tbobs (nchannels ) ,stat= alloc_status(16))
     allocate( radiance % surfemiss (nchannels ) ,stat= alloc_status(17))

     If( any(alloc_status /= 0) ) then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "radiance mem allocation error")' )
           Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAD',1_jpim,ZHOOK_HANDLE)
           Return
     End If
  Else
     ! deallocate radiance results arrays with number of channels
     deallocate( radiance % clear    ,stat=alloc_status(1))
     deallocate( radiance % cloudy   ,stat=alloc_status(2))
     deallocate( radiance % total    ,stat=alloc_status(3))
     deallocate( radiance % bt       ,stat=alloc_status(4))
     deallocate( radiance % bt_clear ,stat=alloc_status(5))
     deallocate( radiance % upclear  ,stat=alloc_status(6))
     deallocate( radiance % dnclear  ,stat=alloc_status(7))
     deallocate( radiance % reflclear,stat=alloc_status(8))
     deallocate( radiance % overcast ,stat=alloc_status(9))
     deallocate( radiance % up ,stat=alloc_status(10))
     deallocate( radiance % down ,stat=alloc_status(11))
     deallocate( radiance % surf ,stat=alloc_status(12))
     deallocate( radiance % satemiss ,stat= alloc_status(13))
     deallocate( radiance % modemiss ,stat= alloc_status(14))
     deallocate( radiance % traemiss ,stat= alloc_status(15))
     deallocate( radiance % tbobs  ,stat= alloc_status(16))
     deallocate( radiance % surfemiss ,stat= alloc_status(17))

     If( any(alloc_status /= 0) ) then
           errorstatus = errorstatus_fatal
           Write( errMessage, '( "radiance mem deallocation error")' )
           Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
           IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAD',1_jpim,ZHOOK_HANDLE)
           Return
     End If

     Nullify( radiance % clear )
     Nullify( radiance % cloudy )
     Nullify( radiance % total )
     Nullify( radiance % bt )
     Nullify( radiance % bt_clear )
     Nullify( radiance % upclear )
     Nullify( radiance % dnclear )
     Nullify( radiance % reflclear )
     Nullify( radiance % overcast )
     Nullify( radiance % up )
     Nullify( radiance % down )
     Nullify( radiance % surf )
     Nullify( radiance % satemiss )
     Nullify( radiance % modemiss )
     Nullify( radiance % traemiss )
     Nullify( radiance % surfemiss )
     Nullify( radiance % tbobs )
     

  EndIf
  IF (LHOOK) CALL DR_HOOK('RTTOV_ALLOC_RAD',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_alloc_rad
