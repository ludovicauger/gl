SUBROUTINE distribtype_ssmi_rain(klog_io, khandle, kpools, kmypools)

!-- Set distribtype@index to 1 for SSMI-RAIN data
!   Author: Anne Fouilloux, 24-Jul-2009

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
use odb_module

implicit none
#include "getdb.h"
#include "abortdb.h"
#include "putdb.h"

INTEGER(KIND=JPIM), intent(in) :: klog_io, khandle
INTEGER(KIND=JPIM), intent(in) :: kpools, kmypools(kpools)

INTEGER(KIND=JPIM)             :: jpool, nrows
INTEGER(KIND=JPIM)             :: ipoolno, iret, info(0)
REAL(KIND=JPRB)                :: zinfo(0)

REAL(KIND=JPRB)                :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('DISTRIBTYPE_SSMI_RAIN',0,ZHOOK_HANDLE)

if (ODBMP_myproc == 1) then
  write(0,'(i3,a,i1,a,2i4,2i12)') it,': DISTRIBTYPE_SSMI_RAIN: khandle =', khandle, &
   & ' : DISTRIBTYPE = 1'
endif

POOL_LOOP: do jpool=1,kpools

  ipoolno = kmypools(jpool)


!-- Get going !!

  CALL getdb('DISTRIBTYPE_SSMI_RAIN', 0, iret, info, 0, zinfo, 0, &
            & MDIDB, -1, ipoolno, MDIDB, MDIDB, MDIDB) !-- Globally sorted ROBHDR is now available 

  nrows = NROWS_ROBHDR

  if (nrows > 0) then ! else no SSMI-RAIN data found

    if (ODBMP_myproc == 1) write(0,*)'DISTRIBTYPE_SSMI_RAIN: iret, nrows=',iret, nrows

    ROBHDR(:, MDB_DISTRIBTYPE_AT_HDR) = 1

  endif
  CALL putdb('DISTRIBTYPE_SSMI_RAIN', 0, iret, info, 0, zinfo, 0)

enddo POOL_LOOP

IF (LHOOK) CALL DR_HOOK('DISTRIBTYPE_SSMI_RAIN',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE distribtype_ssmi_rain
