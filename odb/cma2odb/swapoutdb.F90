SUBROUTINE swapoutdb(cdname, kpoolno, LLsave)
#include "tsmbkind.h"
USE yomdb
USE odb_module
implicit none
INTEGER_M, intent(in) :: kpoolno
character(len=*), intent(in) :: cdname
logical, intent(in) :: LLsave
INTEGER_M ihandle, iret
INTEGER_M,external :: getactivedb
ihandle = getactivedb()
call helber('Begin SWAPOUTDB for "'//trim(cdname)//'" on db='//trim(COPENDB(NACTIVEDB)))
if (LLsave .and. (cdname == '*' .or. cdname == '@desc')) CALL update_desc(kpoolno)
iret = ODB_swapout(ihandle, cdname, poolno=kpoolno, save=LLsave)
call helber('End SWAPOUTDB for "'//trim(cdname)//'"')
END SUBROUTINE swapoutdb
