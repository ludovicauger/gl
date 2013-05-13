INTERFACE
SUBROUTINE ctxputdb(khandle, kctxid, cdhook, kretcode)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
character(len=*), intent(in)  :: cdhook ! trim()'med
INTEGER(KIND=JPIM), intent(in)  :: khandle, kctxid
INTEGER(KIND=JPIM), intent(out) :: kretcode
END SUBROUTINE ctxputdb
END INTERFACE
