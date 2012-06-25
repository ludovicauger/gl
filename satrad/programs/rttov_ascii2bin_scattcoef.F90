!
PROGRAM rttov_ascii2bin_scattcoef
  ! Description:
  ! converts an ascii RTTOV coefficient file to binary format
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
  !    Copyright 2010, EUMETSAT, All Rights Reserved.
  !
  ! Method:
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version   Date     Comment
  ! -------   ----     -------
  !  1.0       29/04/2010  Based on rttov_ascii2bin_coef (T Wilhelmsson)
  !
  ! Code Description:
  !   Language:           Fortran 90.
  !   Software Standards: "European Standards for Writing and
  !     Documenting Exchangeable Fortran 90 Code".
  !
  ! Declarations:
  ! Modules used:
  ! Imported Type Definitions:

  Use rttov_types, Only :  &
        & rttov_coef      ,&
        & rttov_scatt_coef

  Use rttov_const, Only :   &
       & rttov_magic_string  ,     rttov_magic_number  ,&
       & errorstatus_info    ,&
       & errorstatus_success ,&
       & errorstatus_fatal

  Use yomhook   ,Only : lhook,   dr_hook
  Use parkind1, Only : jpim     ,jprb
  Implicit None

#include "rttov_opencoeff.intfb.h"
#include "rttov_read_scattcoeffs.intfb.h"
#include "rttov_errorreport.intfb.h"

  ! Local variables
  !-------------------
  ! coeffiecnt structure
  
  Type(rttov_coef )      :: coef_rttov        ! clear-sky coefficients
  Type(rttov_scatt_coef) :: coef_scatt        ! coefficients

  ! Logical units for input/output
  Integer(Kind=jpim) :: file_id
  ! error return code for subroutines
  Integer(Kind=jpim) :: errorstatus,io_status

  Character (len=80)    :: identifier
  Character (len=32)    :: nameofroutine = 'rttov_ascii2bin_scattcoef' ! name for error message
  Character (len=132)   :: errmessage    ! error message string
  Character (len=256)   :: coeffname     ! file name for coefficient file


  Real(KIND=JPRB) :: ZHOOK_HANDLE

  !- End of header --------------------------------------------------------

  ! let the subroutine choose a logical unit for the file
  If (LHOOK) Call DR_HOOK('RTTOV_ASCII2BIN_SCATTCOEF',0_jpim,ZHOOK_HANDLE)

  Write(*,*) 'enter platform_instrument'
  Read(*,*)  identifier

  file_id = 10

  coeffname = 'mietable_'//Trim(identifier)//'.dat'
  Write(*,*) 'ASCII coefficient file ',coeffname
  Call rttov_opencoeff (errorstatus, coeffname, file_id)
  Call rttov_read_scattcoeffs(errorstatus, coef_rttov, coef_scatt, file_id=file_id)
  Close ( unit = file_id )

  coef_scatt%conv_rain(:) = 1._JPRB/coef_scatt%conv_rain(:)
  coef_scatt%conv_sp  (:) = 1._JPRB/coef_scatt%conv_sp  (:)
  coef_scatt%scale_water = 1._JPRB/coef_scatt%scale_water
  coef_scatt%offset_water = - coef_scatt%offset_water

  coeffname = 'mietable_'//Trim(identifier)//'.bin'
  Write(*,*) 'Binary coefficient file ',coeffname
  Call rttov_opencoeff (errorstatus, coeffname, file_id, for_output=.True., lbinary=.True.)

  ! Write a string that could be displayed
  ! Write a real number to be able to check single/double precision
  Write(file_id, iostat=io_status) rttov_magic_string, rttov_magic_number

  Write(file_id, iostat=io_status) &
         & coef_scatt%mfreqm,      &
         & coef_scatt%mtype,       &
         & coef_scatt%mtemp,       &
         & coef_scatt%mwc        

  Write(file_id, iostat=io_status) coef_scatt%mie_freq (:)

  Write(file_id, iostat=io_status)          &
         & coef_scatt%conv_rain(:),         &
         & coef_scatt%conv_sp(:),           &
         & coef_scatt%conv_liq(:),          &
         & coef_scatt%conv_ice(:),          &
         & coef_scatt%conv_totalice(:),     &
         & coef_scatt%offset_temp_rain,     &
         & coef_scatt%offset_temp_sp,       &
         & coef_scatt%offset_temp_liq,      &
         & coef_scatt%offset_temp_ice,      &
         & coef_scatt%offset_temp_totalice, &
         & coef_scatt%scale_water,          &
         & coef_scatt%offset_water

  Write(file_id, iostat=io_status) coef_scatt % ext(:,:,:,:)
  
  Write(file_id, iostat=io_status) coef_scatt % ssa(:,:,:,:)

  Write(file_id, iostat=io_status) coef_scatt % asp(:,:,:,:)

  Close ( unit = file_id )

  If( io_status /= 0 ) Then
     Write( errMessage, '( "write IO error")' )
     Call Rttov_ErrorReport (errorstatus, errMessage, NameOfRoutine)
     Call abort
  Else
     Write( errMessage, '( "end of write scatt coefficient")' ) 
     Call Rttov_ErrorReport (errorstatus_info, errMessage, NameOfRoutine)
  End If

  If (LHOOK) Call DR_HOOK('RTTOV_ASCII2BIN_SCATTCOEF',1_jpim,ZHOOK_HANDLE)

End Program rttov_ascii2bin_scattcoef
