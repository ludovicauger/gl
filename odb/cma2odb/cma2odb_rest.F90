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
  MOBHDR(J,MDB_procid_AT_index) = KPOOLNO ! IMYPROC
  MOBHDR(J,MDB_target_AT_index) = 0
  MOBHDR(J,MDB_kset_AT_index) = 0
  MOBHDR(J,MDB_tslot_AT_index) = ITSLOT(J)
  MOBHDR(J,MDB_abnob_AT_index) = -abs(MDIDB)
  MOBHDR(J,MLNK_index2hdr(2)) = 1
ENDDO
CALL PUTATDB('@INDEX', -1, INFO, 2)

!-- DDRs --
IF (KDDR > 0) THEN
  INFO(1) = KDDR
  INFO(2) = KPOOLNO
  CALL GETATDB('@DDRS', -1, INFO, 2)
  IOFF = 0
  DO J=1,NLENCD1
    ROBDDR(IOFF+J,MDB_ddrno_AT_ddrs) = 1
    ROBDDR(IOFF+J,MDB_wordno_AT_ddrs) = J
  ENDDO
  IOFF = NLENCD1
  DO J=1,NLENCD2
    ROBDDR(IOFF+J,MDB_ddrno_AT_ddrs) = 2
    ROBDDR(IOFF+J,MDB_wordno_AT_ddrs) = J
  ENDDO
  ROBDDR(1:KDDR,MDB_bulkdata_AT_ddrs) = PDDR(1:KDDR)
  CALL PUTATDB('@DDRS', -1, INFO, 2)
ENDIF

!-- Desc --
INFO(1) = 1
INFO(2) = KPOOLNO
CALL GETATDB('@DESC', -1, INFO, 2)
call util_cgetenv('EXPVER',' ',CLEXPVER,ilen)
CLEXPVER = sadjustr(trim(CLEXPVER))
ROBHDR(1,MDB_expver_AT_desc) = TRANSFER(CLEXPVER,ROBHDR(1,MDB_expver_AT_desc))
ROBHDR(1,MDB_andate_AT_desc) = KANDAT
ROBHDR(1,MDB_antime_AT_desc) = KANTIM
ROBHDR(1,MLNK_desc2ddrs(2))  = KDDR
ROBHDR(1,MLNK_desc2index(2)) = IREP
CALL PUTATDB('@DESC', -1, INFO, 2)

DEALLOCATE(IDATOB)
DEALLOCATE(ITIMOB)
DEALLOCATE(ITSLOT)
deallocate(flag60sec)
END SUBROUTINE cma2odb_rest
