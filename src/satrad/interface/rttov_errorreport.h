Interface
Subroutine rttov_ErrorReport (ErrStatus, ErrMessage, NameOfRoutine)
  Use rttov_const, Only :   &
        & ErrorStatus_text,    &
        & NerrorStatus 
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  Use rttov_global, Only: &
        & verbose_message,     &
        & err_init,            &
        & error_unit 
  Use parkind1, Only : jpim     ,jprb
USE PARKIND1  ,ONLY : JPRB
  Implicit None
  Integer(Kind=jpim) , Intent (in) ::      ErrStatus     ! +ve => fatal error, -ve => warning
  Character (len=*) , Intent (in) :: ErrMessage    ! ..to output
  Character (len=*) , Intent (in) :: NameOfRoutine ! ..calling this one
  Logical :: print_checkinput_warnings
End Subroutine
End Interface
