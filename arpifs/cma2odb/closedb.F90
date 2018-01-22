SUBROUTINE closedb(ldsave)
#ifdef NAG
use f90_unix_io, only: flush
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE yomdb
USE odb_module
USE yomlun, only : NULOUT
USE context, only : mctx_debug_proc
implicit none

#include "getactivedb.func.h"

#include "update_desc.intfb.h"
#include "ctxprint.intfb.h"

logical         , intent(in)    :: ldsave
INTEGER(KIND=JPIM) :: j, iret, ihandle
REAL(KIND=JPRD) :: ZHOOK_HANDLE

#include "activedb.h"
#include "itdef.h"

IF (LHOOK) CALL DR_HOOK('CLOSEDB',0,ZHOOK_HANDLE)

ihandle = getactivedb()
if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,*) ODBMP_myproc, &
   & ': CLOSEDB(db='//trim(COPENDB(NACTIVEDB))//', save mode=',ldsave, &
   & ', handle=',NHANDLEDB(NACTIVEDB),', activedb#=',NACTIVEDB,')' 
endif

if (ldsave) CALL update_desc(-1)

!call getmemstat(0,'In CLOSEDB before ODB_close() of '//trim(COPENDB(NACTIVEDB)))

iret = ODB_close(ihandle, save=ldsave)
NHANDLEDB(NACTIVEDB) = 0
nactivedb(:) = 0
NUMSIMDB = NUMSIMDB - 1
LOOP: do j=1,JPMAXSIMDB
  if (NHANDLEDB(j) > 0) then
    nactivedb(:) = j
    exit LOOP
  endif
enddo LOOP
if (ODBMP_myproc == 1 .and. L_debug) CALL ctxprint(0, 'In CLOSEDB', CACTIVEDB)
if (NULOUT == 20) call flush(NULOUT)

IF (LHOOK) CALL DR_HOOK('CLOSEDB',1,ZHOOK_HANDLE)

#include "activedb_undef.h"
#include "itdef_undef.h"

END SUBROUTINE closedb
