SUBROUTINE update_desc(kpoolno)

!== Update modification time information

#include "tsmbkind.h"

USE yomdb
USE odb_module
USE yomvar, only : NUPTRA

implicit none
INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE
INTEGER_M, intent(in) :: kpoolno
INTEGER_M :: j, iret, ilen
INTEGER_M :: ipoolno, iversion, info(0)
INTEGER_M ModificationDate, ModificationTime
CHARACTER(LEN=8) :: CLENV, CLpoolno
REAL_B :: zinfo(0)
logical LLtranslator

#include "openmp_obs.h"

LLtranslator = (NUPTRA == -9999)

if (.not.LLtranslator) then
  !-- Needlessly expensive update in IFS ? skip it for now
  return
endif

write(CLpoolno,*) kpoolno
call helber('Begin UPDATE_DESC for poolno='//trim(CLpoolno))

ipoolno = kpoolno
iversion = 2
iret = 0
CALL getdb('UPDATE_DESC', iversion, iret, &
            info, 0, zinfo, 0, &
            -1, -1, ipoolno, -1, -1, -1) !-- Get dada into ROBSU

if (NROWS_ROBSU > 0) then
  call util_cgetenv('OWNER',' ',CLENV,ilen)
  if (CLENV == ' ') call util_cgetenv('USER',' ',CLENV,ilen)
  if (CLENV == ' ') call util_cgetenv('LOGNAME',' ',CLENV,ilen)
  if (CLENV == ' ') CLENV = '#unknown'
  CLENV = sadjustr(CLENV)
  CALL cODB_datetime(ModificationDate, ModificationTime)
  do j=1,NROWS_ROBSU
    ROBSU(j,MDB_MODBY_AT_DESC) = TRANSFER(CLENV,ROBSU(j,MDB_MODBY_AT_DESC))
    ROBSU(j,MDB_MODDATE_AT_DESC) = ModificationDate
    ROBSU(j,MDB_MODTIME_AT_DESC) = ModificationTime
  enddo
endif

CALL putdb('UPDATE_DESC', iversion, iret, info, 0, zinfo, 0)
call helber('End UPDATE_DESC for poolno='//trim(CLpoolno))

END SUBROUTINE update_desc
