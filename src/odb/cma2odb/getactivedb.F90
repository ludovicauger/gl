FUNCTION getactivedb()
!*** Returns a HANDLE (not an index) of the currently active database
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
implicit none
INTERFACE
#include "abortdb.h"
END INTERFACE
INTEGER(KIND=JPIM) :: getactivedb
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETACTIVEDB',0,ZHOOK_HANDLE)
if (NUMSIMDB > 0 .AND. NACTIVEDB >= 1 .AND. NACTIVEDB <= JPMAXSIMDB) then
  getactivedb = NHANDLEDB(NACTIVEDB)
else
  getactivedb = 0
  CALL abortdb('GETACTIVEDB','No active databases',NUMSIMDB)
endif
IF (LHOOK) CALL DR_HOOK('GETACTIVEDB',1,ZHOOK_HANDLE)
END FUNCTION getactivedb
