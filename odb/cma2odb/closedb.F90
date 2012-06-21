SUBROUTINE closedb(ldsave)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
USE yomlun, only : NULOUT
USE context, only : mctx_debug_proc
implicit none
INTERFACE
#include "getactivedb.h"
END INTERFACE
logical         , intent(in)    :: ldsave
INTEGER(KIND=JPIM) :: j, iret, ihandle
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('CLOSEDB',0,ZHOOK_HANDLE)
call helber('Begin CLOSEDB')

ihandle = getactivedb()
if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,*) ODBMP_myproc, &
   & ': CLOSEDB(db='//trim(COPENDB(NACTIVEDB))//', save mode=',ldsave, &
   & ', handle=',NHANDLEDB(NACTIVEDB),', activedb#=',NACTIVEDB,')' 
endif

if (ldsave) CALL update_desc(-1)

call getmemstat(0,'In CLOSEDB before ODB_close() of '//trim(COPENDB(NACTIVEDB)))

iret = ODB_close(ihandle, save=ldsave)
NHANDLEDB(NACTIVEDB) = 0
NACTIVEDB = 0
NUMSIMDB = NUMSIMDB - 1
LOOP: do j=1,JPMAXSIMDB
  if (NHANDLEDB(j) > 0) then
    NACTIVEDB = j
    exit LOOP
  endif
enddo LOOP
if (ODBMP_myproc == 1 .and. L_debug) CALL ctxprint(0, 'In CLOSEDB', CACTIVEDB)
if (NULOUT == 20) call flush(NULOUT)

!!call helber('In CLOSEDB, before ODBMP_sync()')
!!CALL syncdb()
call ODBMP_helber('End CLOSEDB')
IF (LHOOK) CALL DR_HOOK('CLOSEDB',1,ZHOOK_HANDLE)
END SUBROUTINE closedb
