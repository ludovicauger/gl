SUBROUTINE swapoutdb(cdname, kpoolno, LLsave)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
implicit none
INTERFACE
#include "getactivedb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: kpoolno
character(len=*), intent(inout) :: cdname
logical, intent(in) :: LLsave
INTEGER(KIND=JPIM) :: ihandle, iret
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('SWAPOUTDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
call helber('Begin SWAPOUTDB for "'//trim(cdname)//'" on db='//trim(COPENDB(NACTIVEDB)))
if (LLsave .and. (cdname == '*' .or. cdname == '@desc')) CALL update_desc(kpoolno)
if (cdname == 'x') cdname='*'   ! meteo-france  batodb  '*'+save sans update_desc
iret = ODB_swapout(ihandle, cdname, poolno=kpoolno, save=LLsave)
call helber('End SWAPOUTDB for "'//trim(cdname)//'"')
IF (LHOOK) CALL DR_HOOK('SWAPOUTDB',1,ZHOOK_HANDLE)
END SUBROUTINE swapoutdb
