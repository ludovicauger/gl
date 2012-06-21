SUBROUTINE syncdb()
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
use odbmp, only : ODBMP_sync
implicit none
CALL ODBMP_sync()
END SUBROUTINE syncdb
