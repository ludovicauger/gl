SUBROUTINE maketimeslot_index(KPOOLNO, KNUMTSL, ktsl)
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMNUMC   ,ONLY : NMDI

USE YOMDB
use odb_module

IMPLICIT NONE
#include "getactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "getatdb.h"
#include "putatdb.h"
INTEGER(KIND=JPIM), INTENT(IN)  :: KPOOLNO, KNUMTSL
INTEGER(KIND=JPIM), INTENT(IN)  :: ktsl(0:KNUMTSL,2)

INTEGER(KIND=JPIM) :: iret, info(2), jts
REAL(KIND=JPRB) :: zinfo(0)
INTEGER(KIND=JPIM), allocatable :: icounts(:), itsl(:,:) ! 1 for timeslot, 2 for enddate, 3 for endtime
INTEGER(KIND=JPIM) :: ihandle, ilen
INTEGER(KIND=JPIM),parameter :: timesort_index_default = 1 ! == yes ; see putatdb.F90 for consistency
INTEGER(KIND=JPIM),save      :: timesort_index = timesort_index_default
logical, save :: first_time = .TRUE.
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MAKETIMESLOT_INDEX',0,ZHOOK_HANDLE)
ihandle = getactivedb()

if (first_time) then
  CALL util_igetenv('ODB_TIMESORT_INDEX', timesort_index_default, timesort_index)
  first_time = .FALSE.
endif

!-- Obtain tslot@index
ilen=0
CALL GETDB('TSLOT', 0, iret, info, 0, ZINFO, 0, &
 & MDIDB, MDIDB, KPOOLNO, MDIDB, MDIDB, MDIDB) !-- data goes to ROBSU 

if (iret /= 0) then
  if (timesort_index /= 0) then
    allocate(icounts(KNUMTSL))
    allocate(itsl(KNUMTSL,3))  ! 1 for timeslot, 2 for enddate, 3 for endtime
    do jts=1,KNUMTSL
      icounts(jts) = count(ROBSU(1:NROWS_ROBSU,MDB_TSLOT_AT_INDEX) == jts)
      itsl(jts, 1) = jts
      itsl(jts, 2) = ktsl(jts,1)  ! end date for this timeslot
      itsl(jts, 3) = ktsl(jts,2)  ! end time for this timeslot
    enddo
    ilen = KNUMTSL
  else ! @index NOT sorted w.r.t. tslot => each individual entry must be recorded
    allocate(icounts(NROWS_ROBSU))
    allocate(itsl(NROWS_ROBSU, 3)) ! 1 for timeslot, 2 for enddate, 3 for endtime
    icounts(:) = 1
    do jts=1,NROWS_ROBSU
      itsl(jts, 1) = ROBSU(jts,MDB_TSLOT_AT_INDEX)
      itsl(jts, 2) = ktsl(int(ROBSU(jts,MDB_TSLOT_AT_INDEX)),1) ! end date for this timeslot
      itsl(jts, 3) = ktsl(int(ROBSU(jts,MDB_TSLOT_AT_INDEX)),2) ! end date for this timeslot
    enddo
    ilen = NROWS_ROBSU
  endif
endif

CALL PUTDB('TSLOT', 0, iret, info, 0, ZINFO, 0)

!-- Timeslot_index for faster/direct access to timeslotted data
iret = ODB_remove(ihandle, '@timeslot_index', poolno=KPOOLNO)
if (ilen /= 0) then
  INFO(1) = ilen
  INFO(2) = KPOOLNO
  CALL GETATDB('@TIMESLOT_INDEX', -1, INFO, 2)
  DO JTS=1,ilen
    ROBHDR(JTS,MDB_TIMESLOT_AT_TIMESLOT_INDEX) = itsl(jts, 1)
    ROBHDR(JTS,MDB_ENDDATE_AT_TIMESLOT_INDEX) = itsl(jts, 2)
    ROBHDR(JTS,MDB_ENDTIME_AT_TIMESLOT_INDEX) = itsl(jts, 3)
    ROBHDR(JTS,MDB_MODSTEP_AT_TIMESLOT_INDEX) = NMDI
    ROBHDR(JTS,MLNK_TIMESLOT_INDEX2INDEX(2)) = icounts(jts)
  ENDDO
  CALL PUTATDB('@TIMESLOT_INDEX', -1, INFO, 2)
  deallocate(icounts)
  deallocate(itsl)
endif

IF (LHOOK) CALL DR_HOOK('MAKETIMESLOT_INDEX',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE maketimeslot_index
