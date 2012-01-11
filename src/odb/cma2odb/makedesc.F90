SUBROUTINE makedesc(KPOOLNO, KANDAT, KANTIM, KNMXUPD, &
      & KLATLON_RAD)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSTDIN , ONLY : NUM_TIME_SLOTS, TIME_INIT_YYYYMMDD, TIME_INIT_HHMMSS  ! to store inidate@desc and initime@desc

USE odb_module
USE yomdb
USE str, only : stransfer

implicit none
INTERFACE
#include "getactivedb.h"
#include "getatdb.h"
#include "putatdb.h"
END INTERFACE

INTEGER(KIND=JPIM), intent(in) :: KPOOLNO, KANDAT, KANTIM, KNMXUPD
INTEGER(KIND=JPIM), intent(in), optional :: KLATLON_RAD

CHARACTER(LEN=8) :: CLENV
INTEGER(KIND=JPIM) :: ihandle, rc, idummy, ilen, info(2),imxup_traj
INTEGER(KIND=JPIM) :: len_timeslot_index
INTEGER(KIND=JPIM) :: CreationDate, CreationTime
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MAKEDESC',0,ZHOOK_HANDLE)
ihandle = getactivedb()

!-- Get lengths
rc = ODB_getsize(ihandle, '@timeslot_index', len_timeslot_index, idummy, poolno=KPOOLNO)

!-- Desc --
rc = ODB_remove(ihandle, '@desc', poolno=KPOOLNO)
INFO(1) = 1
INFO(2) = KPOOLNO
CALL GETATDB('@DESC', -1, INFO, 2)

call util_cgetenv('EXPVER',' ',CLENV,ilen)
CLENV = sadjustr(CLENV)
ROBHDR(1,MDB_EXPVER_AT_DESC) = sTRANSFER(CLENV,ROBHDR(1,MDB_EXPVER_AT_DESC))

call util_cgetenv('CLASS',' ',CLENV,ilen)
CLENV = sadjustr(CLENV)
ROBHDR(1,MDB_CLASS_AT_DESC) = sTRANSFER(CLENV,ROBHDR(1,MDB_CLASS_AT_DESC))

call util_cgetenv('STREAM',' ',CLENV,ilen)
CLENV = sadjustr(CLENV)
ROBHDR(1,MDB_STREAM_AT_DESC) = sTRANSFER(CLENV,ROBHDR(1,MDB_STREAM_AT_DESC))

call util_cgetenv('TYPE',' ',CLENV,ilen)
CLENV = sadjustr(CLENV)
ROBHDR(1,MDB_TYPE_AT_DESC) = sTRANSFER(CLENV,ROBHDR(1,MDB_TYPE_AT_DESC))

ROBHDR(1,MDB_ANDATE_AT_DESC) = KANDAT
ROBHDR(1,MDB_ANTIME_AT_DESC) = KANTIM

ROBHDR(1,MDB_INIDATE_AT_DESC) = TIME_INIT_YYYYMMDD
ROBHDR(1,MDB_INITIME_AT_DESC) = TIME_INIT_HHMMSS
ROBHDR(1, MDB_NUMTSL_AT_DESC) = NUM_TIME_SLOTS

call util_cgetenv('OWNER',' ',CLENV,ilen)
if (CLENV == ' ') call util_cgetenv('USER',' ',CLENV,ilen)
if (CLENV == ' ') call util_cgetenv('LOGNAME',' ',CLENV,ilen)
if (CLENV == ' ') CLENV = '#unknown'
CLENV = sadjustr(CLENV)
ROBHDR(1,MDB_CREABY_AT_DESC) = sTRANSFER(CLENV,ROBHDR(1,MDB_CREABY_AT_DESC))
ROBHDR(1,MDB_MODBY_AT_DESC) = sTRANSFER(CLENV,ROBHDR(1,MDB_MODBY_AT_DESC))

call util_igetenv('MXUP_TRAJ',KNMXUPD,imxup_traj)
ROBHDR(1,MDB_MXUP_TRAJ_AT_DESC) = imxup_traj

CALL cODB_datetime(CreationDate, CreationTime)
ROBHDR(1,MDB_CREADATE_AT_DESC) = CreationDate
ROBHDR(1,MDB_CREATIME_AT_DESC) = CreationTime
ROBHDR(1,MDB_MODDATE_AT_DESC) = CreationDate
ROBHDR(1,MDB_MODTIME_AT_DESC) = CreationTime

if (present(KLATLON_RAD)) then
  ROBHDR(1,MDB_LATLON_RAD_AT_DESC) = KLATLON_RAD
  rc = ODB_setval(ihandle,'$latlon_rad',KLATLON_RAD) ! Add/alter $-variable
endif

ROBHDR(1,MLNK_DESC2TIMESLOT_INDEX(2)) = len_timeslot_index
CALL PUTATDB('@DESC', -1, INFO, 2)
IF (LHOOK) CALL DR_HOOK('MAKEDESC',1,ZHOOK_HANDLE)

END SUBROUTINE makedesc
