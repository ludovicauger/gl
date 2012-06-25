SUBROUTINE addpoolsdb(kpoolno)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
implicit none
INTEGER(KIND=JPIM),INTENT(IN)    :: KPOOLNO 
INTEGER(KIND=JPIM) :: ihandle, iret
INTERFACE
#include "getactivedb.h"
END INTERFACE 
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('ADDPOOLSDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
iret = ODB_addpools(ihandle, kpoolno)
IF (LHOOK) CALL DR_HOOK('ADDPOOLSDB',1,ZHOOK_HANDLE)
END SUBROUTINE addpoolsdb
