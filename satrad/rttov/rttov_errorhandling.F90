!
Subroutine rttov_errorhandling (Err_unit, verbosity_level, print_checkinput_warnings)

  ! Description:
  ! Handling of error messages.
  ! Error messages will be sent on the optional unit number errunit.
  !      Default is the value defined in the module for constants.
  !
  ! The levels of verbosity are
  !  0 = no error messages output
  !  1 = FATAL errors only printed. these are errors which
  !      mean that profile should be aborted (e.g. unphysical
  !      profile input)
  !  2 = WARNING errors only printed. Errors which can allow
  !      the computation to continue but the results may be
  !      suspect (e.g. profile outside basis profile limits)
  !  3 = INFORMATION messages which inform the user about
  !      the computation
  !
  ! Copyright:
  !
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
  !
  !
  ! Current Code Owner: SAF NWP
  !
  ! History:
  ! Version    Date       Comment
  !  1.0    10/03/2003   Original code (P Brunel)
  !  1.1    07/12/2007   add argument for control of checkinput warnings P.B.
  !
  ! Code Description:
  !   FORTRAN 90, following AAPP standards
  !
  ! Declarations
  !
  ! Global variables:
  ! Modules used:
  !
  Use rttov_const, Only :   &
        & errorstatus_info    ,&
        & errorstatus_success ,&
        & errorstatus_fatal   ,&
        & errorstatus_warning ,&
        & ErrorStatus_text,    &
        & NerrorStatus,        &
        & default_err_unit 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

  Use rttov_global, Only: &
        & verbose_message,     &
        & err_init,            &
        & error_unit,          & 
        & verbose_checkinput_warnings

  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  !
  ! Subroutine arguments
  !   Scalar arguments with intent(in):
  Integer(Kind=jpim), Intent (in) :: Err_Unit       ! Logical error unit
  Integer(Kind=jpim), Intent (in) :: verbosity_level
  Logical, Optional,  Intent (in) :: print_checkinput_warnings
!INTF

REAL(KIND=JPRB) :: ZHOOK_HANDLE


  ! local
  !- End of header --------------------------------------------------------


  ! According to the user defined verbosity level
  ! defines the verbose flag for each error level
  ! Default is to output all messages
IF (LHOOK) CALL DR_HOOK('RTTOV_ERRORHANDLING',0_jpim,ZHOOK_HANDLE)
  Select Case ( verbosity_level )
  Case ( 0_jpim )
     verbose_message( errorstatus_success ) = .false.
     verbose_message( errorstatus_warning ) = .false.
     verbose_message( errorstatus_fatal   ) = .false.
     verbose_message( errorstatus_info    ) = .false.
  Case ( 1_jpim )
     verbose_message( errorstatus_success ) = .false.
     verbose_message( errorstatus_warning ) = .false.
     verbose_message( errorstatus_fatal   ) = .true.
     verbose_message( errorstatus_info    ) = .false.
  Case ( 2_jpim )
     verbose_message( errorstatus_success ) = .false.
     verbose_message( errorstatus_warning ) = .true.
     verbose_message( errorstatus_fatal   ) = .true.
     verbose_message( errorstatus_info    ) = .false.
  Case ( 3_jpim )
     verbose_message( errorstatus_success ) = .true.
     verbose_message( errorstatus_warning ) = .true.
     verbose_message( errorstatus_fatal   ) = .true.
     verbose_message( errorstatus_info    ) = .true.
  Case Default
     verbose_message( errorstatus_success ) = .true.
     verbose_message( errorstatus_warning ) = .true.
     verbose_message( errorstatus_fatal   ) = .true.
     verbose_message( errorstatus_info    ) = .true.
  End Select

  ! Definition of the error message logical unit
  ! default is taken from the module for constants
  If( Err_Unit >= 0 ) then
     error_unit = err_unit
  Else
     error_unit = default_err_unit
  EndIf

  If(present (print_checkinput_warnings) ) Then
    verbose_checkinput_warnings = print_checkinput_warnings
  EndIf

  ! setup initialisation flag
  ! This flag is tested by errorreprt subroutine
  err_init = .true.
IF (LHOOK) CALL DR_HOOK('RTTOV_ERRORHANDLING',1_jpim,ZHOOK_HANDLE)

End Subroutine rttov_errorhandling
