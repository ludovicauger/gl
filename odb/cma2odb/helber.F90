SUBROUTINE helber(cdstr)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
use odbmp, only : ODBMP_helber
implicit none
character(len=*), intent(in) :: cdstr
CALL ODBMP_helber(cdstr)
END SUBROUTINE helber
