SUBROUTINE revmatchupdb(num_time_slots, knmxupd, knum_subwindows)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMCOCTP
USE odbsort, only : keysort
USE odbmp, ONLY : ODBMP_myproc, ODBMP_nproc
USE yomvar, only : NUPTRA
USE OML_MOD, ONLY : OML_MAX_THREADS, OML_MY_THREAD

implicit none
INTERFACE
#include "opendb.h"
#include "setactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "swapoutdb.h"
#include "append_num.h"
#include "closedb.h"
#include "storedb.h"
#include "abortdb.h"
END INTERFACE

INTEGER(KIND=JPIM), intent(in) :: num_time_slots, knmxupd, knum_subwindows

INTEGER(KIND=JPIM), parameter :: imult = 100
character(len=4) ::  dbCCMA, dbECMA
INTEGER(KIND=JPIM) :: jt, jt1, jt2, itslot, iret, info(0), jobs
INTEGER(KIND=JPIM) :: info_ccma(2), info_ecma(2), imxupd, iuptra
REAL(KIND=JPRB) :: ZMDI, ZINFO(0)
character(len=64) ::  CLtblname,cdname
INTEGER(KIND=JPIM) :: aDate, aTime, inumt, itsaved
logical :: LL_setactivedb_omp_okay
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZHOMP

#include "openmp_obs.h"

!== Initialize and open databases : 
!   #1 == ECMA (input DB)
!   #2 == CCMA (output DB; to be updated)

IF (LHOOK) CALL DR_HOOK('REVMATCHUPDB',0,ZHOOK_HANDLE)
call obsproc_init(0)

ZMDI = abs(MDIDB)

dbCCMA = 'CCMA'
dbECMA = 'ECMA'

imxupd = knmxupd

CALL OPENDB(dbECMA, 'READONLY', info_ecma, 2)
CALL OPENDB(dbCCMA,      'OLD', info_ccma, 2)

if (imxupd == -1) imxupd = MIN(info_ccma(2),info_ecma(2))

iuptra = NUPTRA
NUPTRA = -9999 ! Turn translator mode on

!== Loop over all time slots (or do all in one go if -1)

jt1 = 1
jt2 = num_time_slots
if (num_time_slots == -1) then
  jt1 = -1
  jt2 = -1
endif

!== Setup OpenMP processing

itsaved = it ! Macro "it" defined as "it_" in ifs/common/itdef.h included by ifs/common/openmp_obs.h
inumt = OML_MAX_THREADS()
LL_setactivedb_omp_okay = (inumt > 1) ! NACTIVEDB & CACTIVEDB are now truly OpenMP-aware
LL_setactivedb_omp_okay = LL_setactivedb_omp_okay .and. (jt1 < jt2)
LL_setactivedb_omp_okay = .FALSE. ! SS/12-May-2008 : Something dodgy going on prevents from using OpenMP hier

!$OMP PARALLEL PRIVATE(ZHOMP,jt,itslot,info,ZINFO,iret,aDate,aTime,it_) IF (LL_setactivedb_omp_okay)
IF (LHOOK) CALL DR_HOOK('REVMATCHUP>OMP',0,ZHOMP)
!$OMP DO SCHEDULE(STATIC,1)
TSL_LOOP: do jt=jt1,jt2
  it = OML_MY_THREAD()

!== Header flags, statuses etc. non-floating point values (and thus ROBSU)

  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5,a,i3)') &
    & aDate, aTime, ' : Processing REVMATCHUP_HDR, timeslot#',jt,' of ',jt2,' ; thread-id = ',it
  endif


!== AF [31/10/2008] update CCMA seqno to subseqno
  write(0,*) 'Subwindow number ', knum_subwindows
!AF  if (knum_subwindows > 0) then
!AF    CALL setactivedb(dbCCMA)
!AF    iret = 0
!AF    CALL GETDB('ADJUST_SEQNOS', 2, iret, info, 0, ZINFO, 0, &
!AF     & -1, itslot, -1, -1, -1, -1)
! revert back subseqno to seqno
!AF    write(0,*) 'Update CCMA seqno to subseqno - NROWS_ROBHDR = ', NROWS_ROBHDR
!AF    do jobs=1,NROWS_ROBHDR
!AF      ROBHDR(jobs,MDBONM) = ROBHDR(jobs,MDB_SUBSEQNO_AT_HDR)  
!AF    end do
!AF    iret = 0
!AF    CALL PUTDB('ADJUST_SEQNOS', 2, iret, info, 0, ZINFO, 0)
!AF  end if


!== Grab my PE's ECMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbECMA)

  iret = 0
  CALL GETDB('REVMATCHUP_HDR', 0, iret, info, 0, ZINFO, 0, &
   & MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) goto 200

!== Grab my PE's CCMA (all pools that belong to me) to ROBHDR

  CALL setactivedb(dbCCMA)

  iret = 0
  CALL GETDB('REVMATCHUP_HDR', 0, iret, info, 0, ZINFO, 0, &
   & MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  if (iret == 0) then
    CACTIVERETR = 'REVMATCHUP_HDR'
    LACTIVERETR = .TRUE.
  endif
  CALL revmatchup_hdr()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('REVMATCHUP_HDR', 0, iret, info, 0, ZINFO, 0)

200 continue

!== BODY-contributions

  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5,a,i3)') &
    & aDate, aTime, ' : Processing REVMATCHUP_BODY, timeslot#',jt,' of ',jt2,' ; thread-id = ',it
  endif

!== Grab my PE's ECMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbECMA)

  iret = 0
  CALL GETDB('REVMATCHUP_BODY', 0, iret, info, 0, ZINFO, 0, &
   & MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (jt == jt2 .and. .not. LL_setactivedb_omp_okay) then
    cdname = '@body'
    CALL swapoutdb(cdname, -1, .FALSE.)
  endif

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle TSL_LOOP

!== Grab my PE's CCMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbCCMA)

  iret = 0
  CALL GETDB('REVMATCHUP_BODY', 0, iret, info, 0, ZINFO, 0, &
   & MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  if (iret == 0) then
    CACTIVERETR = 'REVMATCHUP_BODY'
    LACTIVERETR = .TRUE.
  endif
  CALL revmatchup_body()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('REVMATCHUP_BODY', 0, iret, info, 0, ZINFO, 0)

enddo TSL_LOOP
!$OMP END DO
IF (LHOOK) CALL DR_HOOK('REVMATCHUP>OMP',1,ZHOMP)
!$OMP END PARALLEL

it = itsaved

if (ODBMP_myproc == 1) then
  CALL cODB_datetime(aDate, aTime)
  write(0,'(1x,i8.8,1x,i6.6,a)') &
  & aDate, aTime, ' : REVMATCHUP processing finished.'
endif

!== Finishing up

 9999 continue

CALL setactivedb(dbECMA)
CALL CLOSEDB(.FALSE.)

CALL setactivedb(dbCCMA)
CALL CLOSEDB(.TRUE.)

!== Restore non-translator (or whatever was previous) mode
NUPTRA = iuptra

IF (LHOOK) CALL DR_HOOK('REVMATCHUPDB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE revmatchup_hdr()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBSU,2)
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBHDR,3)
INTEGER(KIND=JPIM) :: jEcma, jCcma, ikey, icount, jrow, jcol
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('REVMATCHUP_HDR',0,ZHOOK_HANDLE)
ikey = 1

do jEcma=1,NROWS_ROBSU
  seqno_Ecma(jEcma,1) = ROBSU(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = jEcma
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & key=ikey) 

do jCcma=1,NROWS_ROBHDR
  seqno_Ccma(jCcma,1) = ROBHDR(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = jCcma
  seqno_Ccma(jCcma,3) = 0
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & key=ikey) 

jCcma = 0
do jEcma=1,NROWS_ROBSU
  INNER: do while (jCcma < NROWS_ROBHDR)
    jCcma = jCcma + 1
    if (seqno_Ecma(jEcma,1) == seqno_Ccma(jCcma,1)) then
      seqno_Ccma(jCcma,3) = seqno_Ecma(jEcma,2)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ccma(:,3) > 0)
if (icount /= NROWS_ROBSU) then
  write(0,*) ODBMP_myproc,' : REVMATCHUP_HDR : icount, NROWS_ROBSU, NROWS_ROBHDR=',&
        &                                      icount, NROWS_ROBSU, NROWS_ROBHDR
  CALL abortdb('REVMATCHUPDB(revmatchup_hdr)', &
   & 'The ECMA-row cannot be matched up with CCMA-row', &
   & NROWS_ROBSU - icount) 
endif

!-- See also ../ddl/revmatchup_hdr.sql
do jcol=1,NCOLS_ROBHDR
  if (jcol == MDBRST .or. jcol == MDBREV1) then
!OCL NOVREC
    do jrow=1,NROWS_ROBHDR
      jCcma = seqno_Ccma(jrow,2)
      jEcma = seqno_Ccma(jrow,3)
      if (jEcma > 0) then
        ROBHDR(jCcma,jcol) = IOR(int(ROBHDR(jCcma,jcol)), int(ROBSU(jEcma,jcol)))
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('REVMATCHUP_HDR',1,ZHOOK_HANDLE)
END SUBROUTINE revmatchup_hdr

SUBROUTINE revmatchup_body()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBSU,3)
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBODY,4)
INTEGER(KIND=JPIM) :: jEcma, jCcma, mkeys(2), icount, jrow, jcol
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('REVMATCHUP_BODY',0,ZHOOK_HANDLE)
mkeys(1) = 1
mkeys(2) = 2

do jEcma=1,NROWS_ROBSU
  seqno_Ecma(jEcma,1) = ROBSU(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = ROBSU(jEcma, MDBESQN)
  seqno_Ecma(jEcma,3) = jEcma
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & multikey=mkeys(1:2)) 

do jCcma=1,NROWS_ROBODY
  seqno_Ccma(jCcma,1) = ROBODY(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = ROBODY(jCcma, MDBESQN)
  seqno_Ccma(jCcma,3) = jCcma
  seqno_Ccma(jCcma,4) = 0
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & multikey=mkeys(1:2)) 

jCcma = 0
do jEcma=1,NROWS_ROBSU
  INNER: do while (jCcma < NROWS_ROBODY)
    jCcma = jCcma + 1
    if (seqno_Ecma(jEcma,1) == seqno_Ccma(jCcma,1) .AND. &
       &seqno_Ecma(jEcma,2) == seqno_Ccma(jCcma,2)) then 
      seqno_Ccma(jCcma,4) = seqno_Ecma(jEcma,3)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ccma(:,4) > 0)
if (icount /= NROWS_ROBSU) then
  write(0,*) ODBMP_myproc,' : REVMATCHUP_BODY : icount, NROWS_ROBSU, NROWS_ROBODY=',&
        &                                       icount, NROWS_ROBSU, NROWS_ROBODY
  CALL abortdb('REVMATCHUPDB(revmatchup_body)', &
   & 'The ECMA-row cannot be matched up with CCMA-row', &
   & NROWS_ROBSU - icount) 
endif

!-- See also ../ddl/revmatchup_body.sql
do jcol=1,NCOLS_ROBODY
  if (jcol == MDBOMN .or. jcol == MDBFGC1 .or. jcol == MDBFGC2) then
!             an_depar@body       fg_check_1@body      fg_check_2@body
!OCL NOVREC
    do jrow=1,NROWS_ROBODY
      jCcma = seqno_Ccma(jrow,3)
      jEcma = seqno_Ccma(jrow,4)
      if (jEcma > 0) then
        ROBODY(jCcma,jcol) = ROBSU(jEcma,jcol)
      endif
    enddo
  else if (jcol == MDBFLG .or. jcol == MDBDSTA .or. jcol == MDBDEV1) then
!                  anflag@body        status@body           event1@body
!OCL NOVREC
    do jrow=1,NROWS_ROBODY
      jCcma = seqno_Ccma(jrow,3)
      jEcma = seqno_Ccma(jrow,4)
      if (jEcma > 0) then
        ROBODY(jCcma,jcol) = IOR(int(ROBODY(jCcma,jcol)), int(ROBSU(jEcma,jcol)))
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('REVMATCHUP_BODY',1,ZHOOK_HANDLE)
END SUBROUTINE revmatchup_body

END SUBROUTINE revmatchupdb
