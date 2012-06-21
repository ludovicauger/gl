SUBROUTINE ctxputdb(khandle, kctxid, kretcode)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
implicit none
INTEGER(KIND=JPIM), intent(in)  :: khandle, kctxid
INTEGER(KIND=JPIM), intent(out) :: kretcode
END SUBROUTINE ctxputdb
