SUBROUTINE swapoutdb(cdname, kpoolno, LLsave)
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
implicit none

#include "getactivedb.func.h"

#include "update_desc.intfb.h"
INTEGER(KIND=JPIM), intent(in) :: kpoolno
character(len=*), intent(inout) :: cdname
logical, intent(in) :: LLsave
INTEGER(KIND=JPIM) :: ihandle, iret
REAL(KIND=JPRD) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SWAPOUTDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
if (LLsave .and. (cdname == '*' .or. cdname == '@desc')) CALL update_desc(kpoolno)
iret = ODB_swapout(ihandle, cdname, poolno=kpoolno, save=LLsave)
IF (LHOOK) CALL DR_HOOK('SWAPOUTDB',1,ZHOOK_HANDLE)
END SUBROUTINE swapoutdb
