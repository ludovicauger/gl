SUBROUTINE loaddb(kpoolno)
#include "tsmbkind.h"
USE odb, only : ODB_load
implicit none
INTEGER_M, intent(in) :: kpoolno
INTEGER_M ihandle, iret
INTEGER_M,external :: getactivedb
ihandle = getactivedb()
iret = ODB_load(ihandle, poolno=kpoolno)
END SUBROUTINE loaddb
