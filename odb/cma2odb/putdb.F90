SUBROUTINE putdb(cdretr, kversion, kret, &
                  kinfo, kinfolen, pinfo, kpinfolen)

#include "tsmbkind.h"

USE yomdb
USE odbshared, only : db_trace
USE odbmp, only : ODBMP_myproc
USE context, only : mctx_debug_proc

implicit none
INTERFACE
#include "getactivedb.h"
#include "abortdb.h"
#include "ctxputdb.h"
END INTERFACE

character(len=*),   intent(in) :: cdretr
INTEGER_M      ,    intent(in) :: kversion
INTEGER_M      , intent(inout) :: kret
INTEGER_M         , intent(in) :: kinfolen, kpinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
REAL_B         , intent(inout) :: pinfo(kpinfolen)

character(len=80) clinfo
INTEGER_M :: ihandle
INTEGER_M :: infotrace(10)
INTEGER_M :: rc, idctx

#include "openmp_obs.h"

!$OMP CRITICAL

ihandle = getactivedb()

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i5,a,i12)') &
      ODBMP_myproc, &
      '> PUTDB[it#',it,'](retr='//trim(cdretr)//', vers=',kversion, &
      ', db='//trim(COPENDB(NACTIVEDB))//')::retcode=',kret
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
  clinfo = 'PUTDB('//trim(cdretr)//')'
  CALL codb_trace(ihandle,1,clinfo,infotrace,2)
endif

if (CACTIVERETR /= cdretr) then
  CALL abortdb('PUTDB', &
       'Wrong retrieval "'//trim(cdretr)//'". Expecting "'//&
       trim(CACTIVERETR)//'"',-1)
endif

!-- Get context id for the current (database,retrieval,version)-triplet
CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, rc)

if (rc < 0) then
  CALL abortdb('PUTDB', &
               'Unable to obtain context id for '// &
               'retrieval="'//trim(cdretr)//'",'// &
               'database="'//trim(COPENDB(NACTIVEDB))//'"', &
               kversion)
endif

CALL ctxputdb(ihandle, idctx, kret)

CACTIVERETR = ' '
LACTIVERETR = .FALSE.

if (db_trace) then
  infotrace(:) = 0
  infotrace(1) = kversion
  infotrace(2) = kret
  infotrace(3) = idctx
  clinfo = 'PUTDB('//trim(cdretr)//')'
  CALL codb_trace(ihandle,0,clinfo,infotrace,3)
endif

 9999 continue

CALL unsetpoolmaskdb(ihandle, idctx)

if (mctx_debug_proc == -1 .or. mctx_debug_proc == ODBMP_myproc) then
  write(0,'(i4,a,i2,a,i5,a,i8)') &
      ODBMP_myproc, &
      '< PUTDB[it#',it,'](retr='//trim(cdretr)//', vers=',kversion, &
      ', db='//trim(COPENDB(NACTIVEDB))//')::retcode=',kret
endif

!$OMP END CRITICAL

END SUBROUTINE putdb
