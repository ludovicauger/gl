SUBROUTINE storedb(kpoolno)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
implicit none

#include "getactivedb.func.h"

#include "update_desc.intfb.h"
INTEGER(KIND=JPIM), intent(in) :: kpoolno
INTEGER(KIND=JPIM) :: ihandle, iret
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('STOREDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
CALL update_desc(kpoolno)
iret = ODB_store(ihandle, poolno=kpoolno)
IF (LHOOK) CALL DR_HOOK('STOREDB',1,ZHOOK_HANDLE)
END SUBROUTINE storedb
