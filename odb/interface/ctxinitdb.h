SUBROUTINE ctxinitdb(cdname, cdretr, kversion, knmxupd)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: cdname, cdretr
INTEGER(KIND=JPIM), intent(in) :: kversion, knmxupd
END SUBROUTINE ctxinitdb
