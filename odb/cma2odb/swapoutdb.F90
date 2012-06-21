SUBROUTINE swapoutdb(cdname, kpoolno, LLsave)
#include "tsmbkind.h"
USE odb, only : ODB_swapout
implicit none
INTEGER_M, intent(in) :: kpoolno
character(len=*), intent(in) :: cdname
logical, intent(in) :: LLsave
INTEGER_M ihandle, iret
INTEGER_M,external :: getactivedb
ihandle = getactivedb()
iret = ODB_swapout(ihandle, cdname, poolno=kpoolno, save=LLsave)
END SUBROUTINE swapoutdb
