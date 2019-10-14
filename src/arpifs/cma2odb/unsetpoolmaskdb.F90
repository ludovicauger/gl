SUBROUTINE unsetpoolmaskdb(khandle, kctxid)

USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE oml_mod  ! Needed by the OpenMP
USE context

implicit none

INTEGER(KIND=JPIM), intent(in) :: khandle, kctxid
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "itdef.h"

IF (LHOOK) CALL DR_HOOK('UNSETPOOLMASKDB',0,ZHOOK_HANDLE)

if (kctxid > 0) then
  if (ctx(kctxid,it)%needs_poolmask) CALL cODB_reset_poolmask(khandle, it)
else
  CALL cODB_reset_poolmask(khandle, it)
endif

IF (LHOOK) CALL DR_HOOK('UNSETPOOLMASKDB',1,ZHOOK_HANDLE)

#include "itdef_undef.h"

END SUBROUTINE unsetpoolmaskdb
