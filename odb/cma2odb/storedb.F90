SUBROUTINE storedb(kpoolno)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
implicit none
INTERFACE
#include "getactivedb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: kpoolno
INTEGER(KIND=JPIM) :: ihandle, iret
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('STOREDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
call helber('Begin STOREDB on db='//trim(COPENDB(NACTIVEDB)))
CALL update_desc(kpoolno)
iret = ODB_store(ihandle, poolno=kpoolno)
call helber('End STOREDB')
IF (LHOOK) CALL DR_HOOK('STOREDB',1,ZHOOK_HANDLE)
END SUBROUTINE storedb
