SUBROUTINE BEXIT(iret)
USE PARKIND1  ,ONLY : JPIM
implicit none
INTEGER(KIND=JPIM), intent(in) :: iret
#ifdef RS6K
call xl__trbk()
#endif
call exit(iret)
END SUBROUTINE BEXIT
