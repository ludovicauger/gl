SUBROUTINE update_desc(kpoolno, &
      & KLATLON_RAD)


!== Update modification time information

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE odb_module
USE yomvar, only : NUPTRA

implicit none
INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: kpoolno
INTEGER(KIND=JPIM), intent(in), optional :: KLATLON_RAD

INTEGER(KIND=JPIM) :: j, iret, ilen
INTEGER(KIND=JPIM) :: ipoolno, iversion, info(0)
INTEGER(KIND=JPIM) :: ModificationDate, ModificationTime
CHARACTER(LEN=8) :: CLENV, CLpoolno
REAL(KIND=JPRB) :: zinfo(0)
logical :: LLtranslator
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('UPDATE_DESC',0,ZHOOK_HANDLE)
LLtranslator = (NUPTRA == -9999)

!if (.not.LLtranslator) then
!  !-- Needlessly expensive update in IFS ? skip it for now
!  IF (LHOOK) CALL DR_HOOK('UPDATE_DESC',1,ZHOOK_HANDLE)
!  return
!endif

write(CLpoolno,*) kpoolno

ipoolno = kpoolno
iversion = 2
iret = 0
CALL getdb('UPDATE_DESC', iversion, iret, &
 & info, 0, zinfo, 0, &
 & -1, -1, ipoolno, -1, -1, -1) !-- Get dada into ROBSU 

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
    if (present(KLATLON_RAD)) then
      ROBSU(j,MDB_LATLON_RAD_AT_DESC) = KLATLON_RAD
    endif
  enddo
endif

CALL putdb('UPDATE_DESC', iversion, iret, info, 0, zinfo, 0)
IF (LHOOK) CALL DR_HOOK('UPDATE_DESC',1,ZHOOK_HANDLE)

END SUBROUTINE update_desc
