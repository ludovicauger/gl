SUBROUTINE revmatchupdb(num_time_slots)

USE PARKIND1  ,ONLY  : JPIM     ,JPRB
USE YOMHOOK   ,ONLY  : LHOOK,   DR_HOOK

USE YOMDB
USE YOMCOCTP
USE odbsort, only    : keysort
USE odbmp, ONLY      : ODBMP_myproc, ODBMP_nproc
USE yomvar, only     : NUPTRA
USE OML_MOD, ONLY    : OML_MAX_THREADS, OML_MY_THREAD
USE yomct0, only     : LECMWF

implicit none
#include "opendb.h"
#include "setactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "swapoutdb.h"
#include "append_num.h"
#include "closedb.h"
#include "storedb.h"
#include "addpoolsdb.h"
#include "abortdb.h"

INTEGER(KIND=JPIM), external   :: isopendb
integer(kind=jpim)             :: iopen

INTEGER(KIND=JPIM), intent(in) :: num_time_slots

INTEGER(KIND=JPIM), parameter  :: imult = 100
INTEGER(KIND=JPIM)             :: ipoolno, nb_distribid
character(len=4)               :: dbCCMA, dbECMA
INTEGER(KIND=JPIM)             :: jt, jt1, jt2, itslot, iret, info(0), jobs
INTEGER(KIND=JPIM)             :: info_ccma(2), info_ecma(2), iuptra
REAL(KIND=JPRB)                :: ZMDI, ZINFO(0)
character(len=64)              ::  CLtblname,cdname
INTEGER(KIND=JPIM)             :: aDate, aTime, inumt, itsaved
logical                        :: LL_setactivedb_omp_okay, opened_here
real(kind=JPRB), allocatable   :: distribid_ccma(:)
REAL(KIND=JPRB)                :: ZHOOK_HANDLE, ZHOMP

#include "openmp_obs.h"

!== Initialize and open databases : 
!   #1 == ECMA (input DB)
!   #2 == CCMA (output DB; to be updated)

IF (LHOOK) CALL DR_HOOK('REVMATCHUPDB',0,ZHOOK_HANDLE)
call obsproc_init(0)

ZMDI = abs(MDIDB)

dbCCMA = 'CCMA'
dbECMA = 'ECMA'

iopen = isopendb(dbECMA)
if ( iopen == 0) then  ! ECMA not open yet; revmatchup not done in the last trajectory
  CALL OPENDB(dbECMA, 'OLD', info_ecma, 2)
  opened_here = .TRUE.
else
  opened_here = .FALSE.
end if
CALL OPENDB(dbCCMA,      'OLD', info_ccma, 2)


iuptra = NUPTRA
NUPTRA = -9999 ! Turn translator mode on

CALL setactivedb(dbCCMA)

!== observations on model grid: target ECMA set to distribid CCMA
iret = 0
CALL GETDB('ADJUST_DISTRIBID', 0, nb_distribid, info, 0, ZINFO, 0, &
   & -1, -1, -1, -1, -1, -1)

if (nb_distribid  > 0 ) then
  allocate(distribid_ccma(nb_distribid))
  distribid_ccma(1:nb_distribid) = ROBHDR(1:nb_distribid, MDB_DISTRIBID_AT_HDR)
  ROBHDR(1:nb_distribid, MDB_TARGET_AT_INDEX) = ROBHDR(1:nb_distribid, MDB_DISTRIBID_AT_HDR)
  iret = 0
  CALL PUTDB('ADJUST_DISTRIBID', 0, iret, info, 0, ZINFO, 0)

!== Read target from ECMA

  CALL setactivedb(dbECMA)

  iret = 0
  CALL GETDB('ADJUST_DISTRIBID', 0, iret, info, 0, ZINFO, 0, &
   & -1, -1, -1, -1, -1, -1)

   if (nb_distribid /= iret ) then
      write(0,*) '**** Warning: nb_distribid = ', nb_distribid, ' is different from iret = ', iret, MDB_TARGET_AT_INDEX
  end if
  ROBHDR(1:nb_distribid, MDB_TARGET_AT_INDEX) = distribid_ccma(:)
  iret = 0
  CALL PUTDB('ADJUST_DISTRIBID', 0, iret, info, 0, ZINFO, 0)
  deallocate(distribid_ccma)
end if


!== Loop over all time slots (or do all in one go if -1)

jt1 = 1
jt2 = num_time_slots
if (num_time_slots == -1) then
  jt1 = -1
  jt2 = -1
endif

TSL_LOOP: do jt=jt1,jt2
  !== Header flags, statuses etc. non-floating point values (and thus ROBSU)

  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5,a,i3)') &
    & aDate, aTime, ' : Processing REVMATCHUP_HDR, timeslot#',jt,' of ',jt2,' ; thread-id = ',it
  endif

!== HDR contribution
  !== Grab my PE's ECMA (all pools that belong to me) to ROBSU


  CALL setactivedb(dbECMA)
  iret = 0
  CALL GETDB('REVMATCHUP_HDR', 0, iret, info, 0, ZINFO, 0, &
   & -1, itslot, -1, -1, -1, -1)

! because putdb is false for ECMA
  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret > 0) then 

!== Grab my PE's CCMA (all pools that belong to me) to ROBHDR

    CALL setactivedb(dbCCMA)

    iret = 0
    CALL GETDB('REVMATCHUP_HDR', 0, iret, info, 0, ZINFO, 0, &
              & -1, itslot, -1, -1, -1, -1)

    if (iret == 0) then
      CACTIVERETR = 'REVMATCHUP_HDR'
      LACTIVERETR = .TRUE.
    else
      CALL revmatchup_hdr()
      if (associated(ROBSU)) then
        deallocate(ROBSU)
        nullify(ROBSU)
      endif
      iret = 0
      CALL PUTDB('REVMATCHUP_HDR', 0, iret, info, 0, ZINFO, 0)
    endif
  endif
    
!== BODY contribution

    if (ODBMP_myproc == 1) then
      CALL cODB_datetime(aDate, aTime)
      write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5,a,i3)') &
      & aDate, aTime, ' : Processing REVMATCHUP_BODY, timeslot#',jt,' of ',jt2,' ; thread-id = ',it
    endif

  !== Grab my PE's ECMA (all pools that belong to me) to ROBSU

    CALL setactivedb(dbECMA)

    iret = 0
    CALL GETDB('REVMATCHUP_BODY', 0, iret, info, 0, ZINFO, 0, &
             & -1, itslot, -1, -1, -1, -1)

    CACTIVERETR = ' '
    LACTIVERETR = .FALSE.

    if (iret == 0 .and. associated(ROBSU)) then
      deallocate(ROBSU)
      nullify(ROBSU)
    endif
    
    if (iret == 0) cycle TSL_LOOP
!== Grab my PE's CCMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbCCMA)

  iret = 0
  CALL GETDB('REVMATCHUP_BODY', 0, iret, info, 0, ZINFO, 0, &
   & -1, itslot, -1, -1, -1, -1)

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

end do TSL_LOOP

if (ODBMP_myproc == 1) then
  CALL cODB_datetime(aDate, aTime)
  write(0,'(1x,i8.8,1x,i6.6,a)') &
  & aDate, aTime, ' : REVMATCHUP processing finished.'
endif


if (opened_here) then
  CALL setactivedb(dbECMA)
  CALL CLOSEDB(.FALSE.)
end if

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
  if (jcol == MDBOMN .or. jcol == MDB_QC_PGE ) then
!             an_depar@body       qc_pge@body  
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

#include "openmp_obs_undef.h"

END SUBROUTINE revmatchupdb
