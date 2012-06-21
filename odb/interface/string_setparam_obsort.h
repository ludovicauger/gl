SUBROUTINE string_setparam_obsort(&
    &log_io, symbol_name, string_value, error_code)

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

INTEGER(KIND=JPIM),       intent(in)  :: log_io
character*(*), intent(in)  :: symbol_name
character*(*), intent(in)  :: string_value
INTEGER(KIND=JPIM),       intent(out) :: error_code
END SUBROUTINE string_setparam_obsort
