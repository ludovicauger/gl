SUBROUTINE loaddb(kpoolno)
#include "tsmbkind.h"
USE yomdb
USE odb_module
implicit none
INTEGER_M, intent(in) :: kpoolno
INTEGER_M ihandle, iret
INTEGER_M,external :: getactivedb
ihandle = getactivedb()
call helber('Begin LOADDB on db='//trim(COPENDB(NACTIVEDB)))
iret = ODB_load(ihandle, poolno=kpoolno)
call helber('End LOADDB')
END SUBROUTINE loaddb
