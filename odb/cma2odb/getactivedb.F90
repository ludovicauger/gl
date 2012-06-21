FUNCTION getactivedb()
!*** Returns a HANDLE (not an index) of the currently active database
#include "tsmbkind.h"
USE yomdb
implicit none
INTERFACE
#include "abortdb.h"
END INTERFACE
INTEGER_M :: getactivedb
if (NUMSIMDB > 0 .AND. NACTIVEDB >= 1 .AND. NACTIVEDB <= JPMAXSIMDB) then
  getactivedb = NHANDLEDB(NACTIVEDB)
else
  getactivedb = 0
  CALL abortdb('GETACTIVEDB','No active databases',NUMSIMDB)
endif
END FUNCTION getactivedb
