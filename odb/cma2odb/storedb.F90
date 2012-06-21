SUBROUTINE storedb(kpoolno)
#include "tsmbkind.h"
USE odb, only : ODB_store
implicit none
INTEGER_M, intent(in) :: kpoolno
INTEGER_M ihandle, iret
INTEGER_M,external :: getactivedb
ihandle = getactivedb()
iret = ODB_store(ihandle, poolno=kpoolno)
END SUBROUTINE storedb
