SUBROUTINE mypoolsdb(kvector, kvector_len, kretcode)
#include "tsmbkind.h"
USE odbutil, only : ODB_poolinfo
USE yomdb, only : NPOOLSDB
implicit none
INTEGER_M, intent(in)  :: kvector_len
INTEGER_M, intent(out) :: kretcode, kvector(kvector_len)
INTEGER_M, external :: getactivedb
INTEGER_M :: ihandle, numpools
ihandle = getactivedb()
numpools = NPOOLSDB(ihandle)
if (numpools <= kvector_len) then
  numpools = ODB_poolinfo(ihandle, kvector)  
endif
kretcode = numpools
END SUBROUTINE mypoolsdb
