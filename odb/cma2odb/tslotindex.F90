SUBROUTINE tslotindex(KPOOLNO,KANDAT,KANTIM,KNUMTSL,KTSL)

#include "tsmbkind.h"

USE yomdb
use odb_module

IMPLICIT NONE
INTERFACE
#include "getactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "getatdb.h"
#include "putatdb.h"
END INTERFACE
INTEGER_M, INTENT(IN)  :: KPOOLNO
INTEGER_M, INTENT(IN)  :: KANDAT, KANTIM, KNUMTSL
INTEGER_M, INTENT(IN)  :: KTSL(0:KNUMTSL,2)

INTEGER_M, ALLOCATABLE :: IDATOB(:), ITIMOB(:), ITSLOT(:)
logical  , ALLOCATABLE :: flag60sec(:) ! Sigh ...!
INTEGER_M :: IREP, INFO(2), J
INTEGER_M :: IHH, IMM, ISS, ilen
REAL_B :: ZINFO(0)
INTEGER_M :: iret, ihandle

#include "openmp_obs.h"

!-- Get time and date records from already stored HDR-table
IREP = 0
CALL GETDB('DATE_AND_TIME', 0, IREP, &
            INFO, 0, ZINFO, 0, &
            -1, -1, KPOOLNO, MDIDB, MDIDB, MDIDB)
ALLOCATE(IDATOB(IREP))
ALLOCATE(ITIMOB(IREP))
ALLOCATE(ITSLOT(IREP))
allocate(flag60sec(IREP))
DO J=1,IREP
   IDATOB(J)  = MOBHDR(J,MDBDAT)
   ITIMOB(J)  = MOBHDR(J,MDBETM)
   ITSLOT(J) = 0
   flag60sec(J) = .FALSE.
ENDDO
CALL PUTDB('DATE_AND_TIME', 0, IREP, &
            INFO, 0, ZINFO, 0)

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
iret = ODB_remove(ihandle, '@index', poolno=KPOOLNO)
INFO(1) = IREP
INFO(2) = KPOOLNO
CALL GETATDB('@INDEX', -1, INFO, 2)
DO J=1,IREP
  MOBHDR(J,MDB_PROCID_AT_INDEX) = KPOOLNO
  MOBHDR(J,MDB_TARGET_AT_INDEX) = 0
  MOBHDR(J,MDB_KSET_AT_INDEX) = 0
  MOBHDR(J,MDB_TSLOT_AT_INDEX) = ITSLOT(J)
  MOBHDR(J,MDB_ABNOB_AT_INDEX) = -abs(MDIDB) ! This abs() convention has to go !!
  MOBHDR(J,MDB_MAPOMM_AT_INDEX) = -abs(MDIDB) ! This abs() convention has to go !!
  MOBHDR(J,MLNK_INDEX2HDR(2)) = 1
ENDDO
CALL PUTATDB('@INDEX', -1, INFO, 2) ! Will/must be sorted w.r.t. MDB_TSLOT_AT_INDEX here

DEALLOCATE(ITSLOT)

END SUBROUTINE tslotindex
