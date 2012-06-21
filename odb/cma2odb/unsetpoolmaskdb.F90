SUBROUTINE unsetpoolmaskdb(khandle, kctxid)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomoml  ! Needed by the OpenMP
USE context

implicit none

INTEGER(KIND=JPIM), intent(in) :: khandle, kctxid
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('UNSETPOOLMASKDB',0,ZHOOK_HANDLE)

!$ CALL COML_SET_LOCK()

if (kctxid > 0) then
  if (ctx(kctxid,it)%needs_poolmask) CALL cODB_reset_poolmask(khandle, it)
else
  CALL cODB_reset_poolmask(khandle, it)
endif

!$ CALL COML_UNSET_LOCK()

IF (LHOOK) CALL DR_HOOK('UNSETPOOLMASKDB',1,ZHOOK_HANDLE)

END SUBROUTINE unsetpoolmaskdb
