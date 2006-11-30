SUBROUTINE BEXIT(iret)
USE PARKIND1  ,ONLY : JPIM
#ifdef NAG
use f90_unix_proc, only: exit
#endif
implicit none
INTEGER(KIND=JPIM), intent(in) :: iret
#ifdef RS6K
call xl__trbk()
#endif
call exit(iret)
END SUBROUTINE BEXIT
