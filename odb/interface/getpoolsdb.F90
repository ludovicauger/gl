FUNCTION getpoolsdb()
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
implicit none
INTEGER(KIND=JPIM) :: getpoolsdb
INTEGER(KIND=JPIM) :: ihandle
INTERFACE
#include "getactivedb.h"
END INTERFACE
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETPOOLSDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
getpoolsdb = ODB_poolinfo(ihandle)
IF (LHOOK) CALL DR_HOOK('GETPOOLSDB',1,ZHOOK_HANDLE)
END FUNCTION getpoolsdb

