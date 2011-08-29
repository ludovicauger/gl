Interface
Subroutine rttov_errorhandling (Err_unit, verbosity_level, print_checkinput_warnings)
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
  Integer(Kind=jpim), Intent (in) :: Err_Unit       ! Logical error unit
  Integer(Kind=jpim), Intent (in) :: verbosity_level
  Logical, Optional,  Intent (in) :: print_checkinput_warnings
End Subroutine
End Interface
