SUBROUTINE cma2odb_rest(KPOOLNO,&
           PDDR,KDDR,KANDAT,KANTIM,KNUMTSL,KTSL)
#include "tsmbkind.h"

USE yomdb
USE YOMCMDDR, ONLY : NLENCD1, NLENCD2
USE str, only : sadjustr
IMPLICIT NONE
INTEGER_M, INTENT(IN)  :: KDDR, KPOOLNO
INTEGER_M, INTENT(IN)  :: KANDAT, KANTIM, KNUMTSL
INTEGER_M, INTENT(IN)  :: KTSL(0:KNUMTSL,2)
REAL_B,    INTENT(IN)  :: PDDR(KDDR)

INTEGER_M, ALLOCATABLE :: IDATOB(:), ITIMOB(:), ITSLOT(:)
logical  , ALLOCATABLE :: flag60sec(:) ! Sigh ...!
INTEGER_M :: IREP, INFO(2), IOFF, J
INTEGER_M :: IHH, IMM, ISS, ilen
CHARACTER(LEN=8) :: CLEXPVER
REAL_B :: ZINFO

#include "openmp_obs.h"

!-- Get time and date records from already stored HDR-table
IREP = 0
CALL GETDB('DATE_AND_TIME', 0, IREP, INFO, 0, ZINFO, 0, &
            -1, -1, KPOOLNO, MDIDB, MDIDB)
ALLOCATE(IDATOB(IREP))
ALLOCATE(ITIMOB(IREP))
ALLOCATE(ITSLOT(IREP))
allocate(flag60sec(IREP))
DO J=1,IREP
   IDATOB(J)  = MOBHDR(J,MDBDAT)
   ITIMOB(J)  = MOBHDR(J,MDBETM)
   ITSLOT(J) = 1
   flag60sec(J) = .FALSE.
ENDDO
CALL PUTDB('DATE_AND_TIME', 0, IREP, INFO, 0, ZINFO, 0)

!-- Fix a known problem, when seconds have value of 60 sec (valid range : 0..59)
!   This the case for some NSATEM (codetype=210) & NSCATT (codetype=122)
!   where time resolution is down to seconds, but the second range goes up
!   and including 60 seconds. Damn !!! (SS)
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

!-- Index (initial & unsorted) --
INFO(1) = IREP
INFO(2) = KPOOLNO
CALL GETATDB('@INDEX', -1, INFO, 2)
DO J=1,IREP
  MOBHDR(J,MDB_PROCID_AT_INDEX) = KPOOLNO ! IMYPROC
  MOBHDR(J,MDB_TARGET_AT_INDEX) = 0
  MOBHDR(J,MDB_KSET_AT_INDEX) = 0
  MOBHDR(J,MDB_TSLOT_AT_INDEX) = ITSLOT(J)
  MOBHDR(J,MDB_ABNOB_AT_INDEX) = -ABS(MDIDB)
  MOBHDR(J,MLNK_INDEX2HDR(2)) = 1
ENDDO
CALL PUTATDB('@INDEX', -1, INFO, 2)

!-- DDRs --
IF (KDDR > 0) THEN
  INFO(1) = KDDR
  INFO(2) = KPOOLNO
  CALL GETATDB('@DDRS', -1, INFO, 2)
  IOFF = 0
  DO J=1,NLENCD1
    ROBDDR(IOFF+J,MDB_DDRNO_AT_DDRS) = 1
    ROBDDR(IOFF+J,MDB_WORDNO_AT_DDRS) = J
  ENDDO
  IOFF = NLENCD1
  DO J=1,NLENCD2
    ROBDDR(IOFF+J,MDB_DDRNO_AT_DDRS) = 2
    ROBDDR(IOFF+J,MDB_WORDNO_AT_DDRS) = J
  ENDDO
  ROBDDR(1:KDDR,MDB_BULKDATA_AT_DDRS) = PDDR(1:KDDR)
  CALL PUTATDB('@DDRS', -1, INFO, 2)
ENDIF

!-- Desc --
INFO(1) = 1
INFO(2) = KPOOLNO
CALL GETATDB('@DESC', -1, INFO, 2)
call util_cgetenv('EXPVER',' ',CLEXPVER,ilen)
CLEXPVER = sadjustr(trim(CLEXPVER))
ROBHDR(1,MDB_EXPVER_AT_DESC) = TRANSFER(CLEXPVER,ROBHDR(1,MDB_EXPVER_AT_DESC))
ROBHDR(1,MDB_ANDATE_AT_DESC) = KANDAT
ROBHDR(1,MDB_ANTIME_AT_DESC) = KANTIM
ROBHDR(1,MLNK_DESC2DDRS(2))  = KDDR
ROBHDR(1,MLNK_DESC2INDEX(2)) = IREP
CALL PUTATDB('@DESC', -1, INFO, 2)

DEALLOCATE(IDATOB)
DEALLOCATE(ITIMOB)
DEALLOCATE(ITSLOT)
deallocate(flag60sec)
END SUBROUTINE cma2odb_rest
