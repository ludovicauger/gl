SUBROUTINE tslotindex(KPOOLNO,KANDAT,KANTIM,KNUMTSL,KTSL)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE yomdb
USE yomct0    ,only : LECMWF
use odb_module

IMPLICIT NONE
#include "getactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "getatdb.h"
#include "putatdb.h"
INTEGER(KIND=JPIM), INTENT(IN)  :: KPOOLNO
INTEGER(KIND=JPIM), INTENT(IN)  :: KANDAT, KANTIM, KNUMTSL
INTEGER(KIND=JPIM), INTENT(IN)  :: KTSL(0:KNUMTSL,2)

INTEGER(KIND=JPIM), ALLOCATABLE :: IDATOB(:), ITIMOB(:), ITSLOT(:)
logical           , ALLOCATABLE :: flag60sec(:) ! Sigh ...!
INTEGER(KIND=JPIM)              :: IREP, INFO(4), J
INTEGER(KIND=JPIM)              :: IHH, IMM, ISS, ilen, irows, icols
REAL(KIND=JPRB)                 :: ZINFO(0)
INTEGER(KIND=JPIM)              :: iret, ihandle, rc
logical                         :: LLhas_index = .FALSE.
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE

#include "openmp_obs.h"

!-- Get time and date records from already stored HDR-table
IF (LHOOK) CALL DR_HOOK('TSLOTINDEX',0,ZHOOK_HANDLE)
IREP = 0
CALL GETDB('DATE_AND_TIME', 0, IREP, &
 & INFO, 0, ZINFO, 0, &
 & -1, -1, KPOOLNO, MDIDB, MDIDB, MDIDB) 
!*AFwrite(0,*) 'IREP-1 = ', IREP
 if (IREP > 0 ) then
ALLOCATE(IDATOB(IREP))
ALLOCATE(ITIMOB(IREP))
ALLOCATE(ITSLOT(IREP))
allocate(flag60sec(IREP))
DO J=1,IREP
  IDATOB(J)  = ROBHDR(J,MDBDAT)
  ITIMOB(J)  = ROBHDR(J,MDBETM)
  ITSLOT(J) = 0
  flag60sec(J) = .FALSE.
ENDDO
CALL PUTDB('DATE_AND_TIME', 0, IREP, &
 & INFO, 0, ZINFO, 0) 
!*AFwrite(0,*) 'IREP-2 = ', IREP

!-- Fix a known problem, when seconds have value of 60 sec (valid range : 0..59)
!   This the case for some NSATEM (codetype=210) & NSCATT (codetype=122)
!   where time resolution is down to seconds, but the second range goes up
!   and including 60 seconds. Perkee !!! (SS)
!   Note: We don't bother adjusting the date, since it is not done in IFS either.
!         Also, the adjustment is internal to this routine and will NOT
!         alter any timestamps (date & time) in the database
DO J=1,IREP
  IF (MOD(ITIMOB(J),100) == 60) THEN
    ISS = 00
    IMM = MOD(ITIMOB(J)/100,100) + 1
    IHH = ITIMOB(J)/10000
    IF (IMM == 60) THEN
      IMM = 00
      IHH = IHH + 1
    ENDIF
    ITIMOB(J) = IHH*10000 + IMM*100 + ISS
    flag60sec(J) = .TRUE.
  ENDIF
ENDDO

!-- Create timeslots --
CALL TSLOTDB(IREP, IDATOB, ITIMOB, ITSLOT, KNUMTSL, KTSL, flag60sec)


DEALLOCATE(IDATOB)
DEALLOCATE(ITIMOB)
deallocate(flag60sec)

!-- Index (initial & unsorted) --
ihandle = getactivedb()
if (LECMWF) then
! index table may have been created already. Check before removing it
  rc = ODB_getsize(ihandle, '@index', irows, icols, poolno=kpoolno)
  LLhas_index = (irows > 0)

end if
!*AFwrite(0,*) 'LLhas_index = ', LLhas_index
if (.not. LLhas_index)  then
  iret = ODB_remove(ihandle, '@index', poolno=KPOOLNO)
  INFO(1) = IREP
  INFO(2) = KPOOLNO
  CALL GETATDB('@INDEX', -1, INFO, 2)
else ! ECMWF index table already created
  info(1) = -1
  info(2) = kpoolno
  CALL GETATDB('@INDEX', -1, INFO, 2)
  iret = ODB_remove(ihandle, '@index', poolno=KPOOLNO)
!*AF  write(0,*) 'tslotindex after ODB_remove iret = ', iret, irep, info(1), info(2)
  IREP = info(1)
end if
DO J=1,IREP
  ROBHDR(J,MDB_PROCID_AT_INDEX) = KPOOLNO
  ROBHDR(J,MDB_TARGET_AT_INDEX) = 0
  ROBHDR(J,MDB_KSET_AT_INDEX) = 0
  ROBHDR(J,MDB_TSLOT_AT_INDEX) = ITSLOT(J)
  ROBHDR(J,MDB_ABNOB_AT_INDEX) = -abs(MDIDB)
  ROBHDR(J,MDB_MAPOMM_AT_INDEX) = -abs(MDIDB)
  ROBHDR(J,MDB_MAPTOVSCV_AT_INDEX) = -abs(MDIDB)
  ROBHDR(J,MLNK_INDEX2HDR(2)) = 1
!*AF  write(0,*) 'ROBHDR(J,MDB_TSLOT_AT_INDEX) = ', kpoolno, J, MDB_TSLOT_AT_INDEX, ROBHDR(J,MDB_TSLOT_AT_INDEX) 
ENDDO
info(1) = IREP
info(2) = kpoolno
!*AFwrite(0,*) 'before putatdb @INDEX in tslotindex info = ', info(1:2)
CALL PUTATDB('@INDEX', -1, INFO, 2) ! Will/must be sorted w.r.t. MDB_TSLOT_AT_INDEX here

DEALLOCATE(ITSLOT)
end if
IF (LHOOK) CALL DR_HOOK('TSLOTINDEX',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE tslotindex
