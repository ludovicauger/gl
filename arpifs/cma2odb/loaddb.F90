SUBROUTINE loaddb(kpoolno)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
implicit none

#include "getactivedb.func.h"

INTEGER(KIND=JPIM), intent(in) :: kpoolno
INTEGER(KIND=JPIM) :: ihandle, iret
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('LOADDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
iret = ODB_load(ihandle, poolno=kpoolno)
IF (LHOOK) CALL DR_HOOK('LOADDB',1,ZHOOK_HANDLE)
END SUBROUTINE loaddb
