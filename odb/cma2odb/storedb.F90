SUBROUTINE storedb(kpoolno)
#include "tsmbkind.h"
USE yomdb
USE odb_module
implicit none
INTEGER_M, intent(in) :: kpoolno
INTEGER_M ihandle, iret
INTEGER_M,external :: getactivedb
ihandle = getactivedb()
call helber('Begin STOREDB on db='//trim(COPENDB(NACTIVEDB)))
CALL update_desc(kpoolno)
iret = ODB_store(ihandle, poolno=kpoolno)
call helber('End STOREDB')
END SUBROUTINE storedb
