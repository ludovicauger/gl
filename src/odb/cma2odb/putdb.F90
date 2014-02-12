SUBROUTINE putdb(cdretr, kversion, kret, &
 & kinfo, kinfolen, pinfo, kpinfolen) 

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE oml_mod
USE yomdb
USE odbshared, only : db_trace
USE odbmp, only : ODBMP_myproc
USE context, only : mctx_debug_proc

implicit none
#include "abortdb.h"
#include "getactivedb.h"
#include "ctxputdb.h"
#include "append_num.h"

character(len=*),   intent(in) :: cdretr
INTEGER(KIND=JPIM)      ,    intent(in) :: kversion
INTEGER(KIND=JPIM)      , intent(inout) :: kret
INTEGER(KIND=JPIM)         , intent(in) :: kinfolen, kpinfolen
INTEGER(KIND=JPIM)      , intent(inout) :: kinfo(kinfolen)
REAL(KIND=JPRB)         , intent(inout) :: pinfo(kpinfolen)

character(len=80) ::  clinfo
character(len=len(cdretr)+20) clhook
INTEGER(KIND=JPIM) :: ilen_clhook
INTEGER(KIND=JPIM) :: ihandle
INTEGER(KIND=JPIM) :: infotrace(10)
INTEGER(KIND=JPIM) :: rc, idctx, ifailmsg
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "activedb.h"
#include "openmp_obs.h"

ilen_clhook = len(clhook)
IF (LHOOK) CALL APPEND_NUM(CLHOOK, 'PUTDB:'//trim(cdretr), kversion, &
                          &cdelim=',', kdoutlen=ilen_clhook)
IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),0,ZHOOK_HANDLE)

ihandle = getactivedb()

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i5,a,i12)') &
   & ODBMP_myproc, &
   & '> PUTDB[it#',it,'](retr='//trim(cdretr)//', vers=',kversion, &
   & ', db='//trim(COPENDB(NACTIVEDB))//')::retcode=',kret 
endif

idctx = -1

if (.not.LACTIVERETR) then
  kret = 0
  goto 9999
endif

if (db_trace) then
  infotrace(:) = 0
  infotrace(1) = kversion
  infotrace(2) = kret
  CALL codb_trace(ihandle,1,'PUTDB('//trim(cdretr)//')',infotrace,2)
endif

if (CACTIVERETR /= cdretr) then
  CALL abortdb('PUTDB', &
   & 'Wrong retrieval "'//trim(cdretr)//'". Expecting "'//&
   & trim(CACTIVERETR)//'"',-1) 
endif

!$ CALL OML_SET_LOCK

!-- Get context id for the current (database,retrieval,version)-triplet
ifailmsg = 1
CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, ifailmsg, rc)

!$ CALL OML_UNSET_LOCK

if (rc < 0) then
  write(0,*)'*** Error in PUTDB: Failed to obtain context id : rc =',rc
  write(0,*)'    Retr="'//trim(cdretr)//'", DB="'//trim(COPENDB(NACTIVEDB))//&
      '", kversion=',kversion
  CALL abortdb('PUTDB', &
   & 'Unable to obtain context id for '// &
   & 'retrieval="'//trim(cdretr)//'",'// &
   & 'database="'//trim(COPENDB(NACTIVEDB))//'"', &
   & kversion) 
endif

CALL ctxputdb(ihandle, idctx, 'CTX'//CLHOOK(1:ilen_clhook), kret)

CACTIVERETR = ' '
LACTIVERETR = .FALSE.

if (db_trace) then
  infotrace(:) = 0
  infotrace(1) = kversion
  infotrace(2) = kret
  infotrace(3) = idctx
  CALL codb_trace(ihandle,0,'PUTDB('//trim(cdretr)//')',infotrace,3)
endif

9999 continue

CALL unsetpoolmaskdb(ihandle, idctx)

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i5,a,i12)') &
   & ODBMP_myproc, &
   & '< PUTDB[it#',it,'](retr='//trim(cdretr)//', vers=',kversion, &
   & ', db='//trim(COPENDB(NACTIVEDB))//')::retcode=',kret 
endif

IF (LHOOK) CALL DR_HOOK(CLHOOK(1:ilen_clhook),1,ZHOOK_HANDLE)

#include "activedb_undef.h"
#include "openmp_obs_undef.h"

END SUBROUTINE putdb
