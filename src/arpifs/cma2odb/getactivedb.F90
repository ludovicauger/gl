FUNCTION getactivedb(kit)
!*** Returns a HANDLE (not an index) of the currently active database
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
implicit none

#include "abortdb.intfb.h"

INTEGER(KIND=JPIM), INTENT(IN), OPTIONAL :: kit
INTEGER(KIND=JPIM) :: getactivedb
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "activedb.h"
#include "itdef.h"

IF (LHOOK) CALL DR_HOOK('GETACTIVEDB',0,ZHOOK_HANDLE)
IF (PRESENT(kit)) it = kit ! Macro "it" defined as "it_" in ifs/common/itdef.h
if (NUMSIMDB > 0 .AND. NACTIVEDB >= 1 .AND. NACTIVEDB <= JPMAXSIMDB) then
  getactivedb = NHANDLEDB(NACTIVEDB)
else
  getactivedb = 0
  CALL abortdb('GETACTIVEDB','No active databases',NUMSIMDB)
endif
IF (LHOOK) CALL DR_HOOK('GETACTIVEDB',1,ZHOOK_HANDLE)

#include "activedb_undef.h"
#include "itdef_undef.h"

END FUNCTION getactivedb
