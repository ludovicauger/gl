SUBROUTINE setpoolmaskdb(khandle, kctxid, kversion, &
 & cdlabel, kvlabel, &
 & ktslot, kobstype, kcodetype, ksensor, &
 & ksubtype, kbufrtype, ksatinst) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomoml  ! Needed by the OpenMP
USE context

implicit none
INTERFACE
#include "apply_poolmasking.h"
END INTERFACE

INTEGER(KIND=JPIM), intent(in) :: khandle, kctxid, kversion, kvlabel
character(len=*), intent(in) :: cdlabel
INTEGER(KIND=JPIM), intent(in) :: ktslot, kobstype, kcodetype, ksensor
INTEGER(KIND=JPIM), intent(in) :: ksubtype, kbufrtype, ksatinst

INTEGER(KIND=JPIM) :: iversion
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('SETPOOLMASKDB',0,ZHOOK_HANDLE)
iversion = -1 ! The default will just reset poolmasking

if (kctxid > 0) then
  if (ctx(kctxid,it)%needs_poolmask) iversion = kversion
endif

!$ CALL COML_SET_LOCK()

CALL apply_poolmasking(khandle, iversion, &
 & cdlabel, kvlabel, &
 & ktslot, kobstype, kcodetype, ksensor, &
 & ksubtype, kbufrtype, ksatinst) 

!$ CALL COML_UNSET_LOCK()

IF (LHOOK) CALL DR_HOOK('SETPOOLMASKDB',1,ZHOOK_HANDLE)

END SUBROUTINE setpoolmaskdb
