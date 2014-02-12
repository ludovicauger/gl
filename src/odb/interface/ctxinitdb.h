INTERFACE
SUBROUTINE ctxinitdb(cdname, cdretr, kversion, knmxupd, knmxenkf, knmxenda, knmxfcdiag)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in) :: cdname, cdretr
INTEGER(KIND=JPIM), intent(in) :: kversion, knmxupd, knmxenkf, knmxenda, knmxfcdiag
END SUBROUTINE ctxinitdb
END INTERFACE
