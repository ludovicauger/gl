SUBROUTINE putdb(cdretr, kversion, kret, &
                  kinfo, kinfolen, pinfo, kpinfolen)

#include "tsmbkind.h"

USE yomdb
USE odbshared, only : db_trace

implicit none

character(len=*),   intent(in) :: cdretr
INTEGER_M      ,    intent(in) :: kversion
INTEGER_M      , intent(inout) :: kret
INTEGER_M         , intent(in) :: kinfolen, kpinfolen
INTEGER_M      , intent(inout) :: kinfo(kinfolen)
REAL_B         , intent(inout) :: pinfo(kpinfolen)

INTEGER_M :: ihandle
INTEGER_M :: infotrace(10)
INTEGER_M :: rc, idctx
INTEGER_M,external :: getactivedb

#include "openmp_obs.h"

!$ CALL OML_SET_LOCK()

ihandle = getactivedb()

if (CACTIVERETR == ' ') then
  kret = 0
  goto 9999
endif

if (db_trace) then
  infotrace(:) = 0
  infotrace(1) = kversion
  infotrace(2) = kret
  CALL codb_trace(ihandle,1,'PUTDB('//trim(cdretr)//')',&
                  infotrace, 2)
endif

if (CACTIVERETR /= cdretr) then
  if (CACTIVERETR == ' ') then
    CALL abortdb('PUTDB', &
        'No active retrieval for "'//trim(cdretr)//'"',-1)
  else
    CALL abortdb('PUTDB', &
         'Wrong retrieval "'//trim(cdretr)//'". Active one is "'//&
         trim(CACTIVERETR)//'"',-2)
  endif
endif

!-- Get context id for the current (database,retrieval,version)-triplet
CALL ctxid(COPENDB(NACTIVEDB), cdretr, kversion, idctx, rc)

if (rc < 0) then
  CALL abortdb('PUTDB', &
               'Unable to obtain context id for "'//trim(cdretr)//'"',&
               kversion)
endif

CALL ctxputdb(ihandle, idctx, kret)

CACTIVERETR = ' '

if (db_trace) then
  infotrace(:) = 0
  infotrace(1) = kversion
  infotrace(2) = kret
  infotrace(3) = idctx
  CALL codb_trace(ihandle,0,'PUTDB('//trim(cdretr)//')',&
                  infotrace, 3)
endif

 9999 continue

!$ CALL OML_UNSET_LOCK()

END SUBROUTINE putdb
