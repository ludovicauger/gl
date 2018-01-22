SUBROUTINE setpoolmaskdb(khandle, kctxid, kversion, &
 & cdlabel, kvlabel, &
 & ktslot, kobstype, kcodetype, ksensor, &
 & ksubtype, kbufrtype, ksatinst) 

USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE oml_mod  ! Needed by the OpenMP
USE context

implicit none
#include "apply_poolmasking.h"

INTEGER(KIND=JPIM), intent(in) :: khandle, kctxid, kversion, kvlabel
character(len=*), intent(in) :: cdlabel
INTEGER(KIND=JPIM), intent(in) :: ktslot, kobstype, kcodetype, ksensor
INTEGER(KIND=JPIM), intent(in) :: ksubtype, kbufrtype, ksatinst

INTEGER(KIND=JPIM) :: iversion
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('SETPOOLMASKDB',0,ZHOOK_HANDLE)
iversion = -1 ! The default will just reset poolmasking

if (kctxid > 0) then
  if (ctx(kctxid,it)%needs_poolmask) iversion = kversion
endif

!$ CALL OML_SET_LOCK

CALL apply_poolmasking(khandle, iversion, &
 & cdlabel, kvlabel, &
 & ktslot, kobstype, kcodetype, ksensor, &
 & ksubtype, kbufrtype, ksatinst) 

!$ CALL OML_UNSET_LOCK

IF (LHOOK) CALL DR_HOOK('SETPOOLMASKDB',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE setpoolmaskdb
