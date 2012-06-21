SUBROUTINE storedb(kpoolno)
#include "tsmbkind.h"
USE yomdb
USE odb_module
implicit none
INTERFACE
#include "getactivedb.h"
END INTERFACE
INTEGER_M, intent(in) :: kpoolno
INTEGER_M ihandle, iret
ihandle = getactivedb()
call helber('Begin STOREDB on db='//trim(COPENDB(NACTIVEDB)))
CALL update_desc(kpoolno)
iret = ODB_store(ihandle, poolno=kpoolno)
call helber('End STOREDB')
END SUBROUTINE storedb
