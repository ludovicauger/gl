SUBROUTINE copieradsta(cdname_in,cdname_out,kpools,kpoolids)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCOCTP, only : NRADAR
USE odb_module
USE yomdb
implicit none
character(len=*), intent(in) :: cdname_in,cdname_out
INTEGER(KIND=JPIM), intent(in) :: kpools,kpoolids(kpools)
END SUBROUTINE copieradsta
