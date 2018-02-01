FUNCTION getpoolsdb()
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
implicit none
INTEGER(KIND=JPIM) :: getpoolsdb
INTEGER(KIND=JPIM) :: ihandle

#include "getactivedb.func.h"

REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('GETPOOLSDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
getpoolsdb = ODB_poolinfo(ihandle)
IF (LHOOK) CALL DR_HOOK('GETPOOLSDB',1,ZHOOK_HANDLE)
END FUNCTION getpoolsdb

