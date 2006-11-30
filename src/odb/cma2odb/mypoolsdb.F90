SUBROUTINE mypoolsdb(kvector, kvector_len, kretcode)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE odbutil, only : ODB_poolinfo
USE yomdb
implicit none
INTERFACE
#include "getactivedb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in)  :: kvector_len
INTEGER(KIND=JPIM), intent(out) :: kretcode, kvector(kvector_len)
INTEGER(KIND=JPIM) :: ihandle, numpools
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('MYPOOLSDB',0,ZHOOK_HANDLE)
ihandle = getactivedb()
numpools = NPOOLSDB(ihandle)
if (numpools <= kvector_len) then
  numpools = ODB_poolinfo(ihandle, kvector)  
endif
kretcode = numpools
IF (LHOOK) CALL DR_HOOK('MYPOOLSDB',1,ZHOOK_HANDLE)
END SUBROUTINE mypoolsdb
