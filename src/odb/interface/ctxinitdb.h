SUBROUTINE ctxinitdb(cdname, cdretr, kversion, knmxupd, knmxenkf)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: cdname, cdretr
INTEGER(KIND=JPIM), intent(in) :: kversion, knmxupd, knmxenkf
END SUBROUTINE ctxinitdb
