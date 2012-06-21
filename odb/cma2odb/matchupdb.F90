SUBROUTINE matchupdb(num_time_slots, LDfintraj_ECMA, LD_internal_odb2ecma)

#include "tsmbkind.h"

USE YOMDB
USE YOMCOCTP, only : NGTHRB, NSATEM, NGTHR1
USE odbmp, ONLY : ODBMP_myproc, ODBMP_nproc

implicit none

INTEGER_M, intent(in) :: num_time_slots
logical,   intent(in) :: LDfintraj_ECMA, LD_internal_odb2ecma

INTEGER_M, parameter :: imult = 100
character(len=4) dbCCMA, dbECMA
INTEGER_M :: jt, jt1, jt2, itslot, iret, info(0), ictype(2), jtype, itype, ipid
INTEGER_M :: info_ccma(2), info_ecma(2), ipools, imxupd
INTEGER_M, external :: getpid
REAL_B :: ZMDI, Z, ZINFO

#include "openmp_obs.h"

!== Initialize and open databases : 
!   #1 == CCMA (input DB)
!   #2 == ECMA (output DB; to be updated)

call obsproc_init(0, .FALSE.)

ZMDI = abs(MDIDB)

dbCCMA = 'CCMA'
dbECMA = 'ECMA'

CALL OPENDB(dbCCMA, 'READONLY', info_ccma, 2)
CALL OPENDB(dbECMA,      'OLD', info_ecma, 2)

!== Loop over all time slots (or do all in one go if -1)

jt1 = 1
jt2 = num_time_slots
if (num_time_slots == -1) then
  jt1 = -1
  jt2 = -1
endif

!== Header flags, statuses etc. non-floating point values (and thus MOBSU)

do jt=jt1,jt2
  itslot = jt

!== Grab my PE's CCMA (all pools that belong to me) to MOBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  CALL GETDB('MATCHUP_HDR', 0, iret, info, 0, ZINFO, 0, &
              MDIDB, itslot, -1, MDIDB, MDIDB)

  CACTIVERETR = ' '

  if (iret == 0 .and. associated(MOBSU)) then
    deallocate(MOBSU)
    nullify(MOBSU)
  endif

!== Grab my PE's ECMA (all pools that belong to me) to ROBHDR

  CALL setactivedb(dbECMA)

  iret = 0
  CALL GETDB('MATCHUP_HDR', 0, iret, info, 0, ZINFO, 0, &
              MDIDB, itslot, -1, MDIDB, MDIDB)

  if (iret == 0) CACTIVERETR = 'MATCHUP_HDR'
  CALL matchup_hdr()
  if (associated(MOBSU)) then
    deallocate(MOBSU)
    nullify(MOBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_HDR', 0, iret, info, 0, ZINFO, 0)

enddo

!== BODY-contributions

do jt=jt1,jt2
  itslot = jt

!== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  CALL GETDB('MATCHUP_BODY', 0, iret, info, 0, ZINFO, 0, &
              MDIDB, itslot, -1, MDIDB, MDIDB)

  CACTIVERETR = ' '

  if (jt == jt2) then
    CALL swapoutdb('@body'  , -1, .FALSE.)
    CALL swapoutdb('@update', -1, .FALSE.)
  endif

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

!== Grab my PE's ECMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbECMA)

  iret = 0
  CALL GETDB('MATCHUP_BODY', 0, iret, info, 0, ZINFO, 0, &
              MDIDB, itslot, -1, MDIDB, MDIDB)

  if (iret == 0) CACTIVERETR = 'MATCHUP_BODY'
  CALL matchup_body()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_BODY', 0, iret, info, 0, ZINFO, 0)

enddo

!== The update-dependent skin temperatures

ictype(1) = NGTHRB 
ictype(2) = NGTHR1

do jtype=1,2
  itype=ictype(jtype)* imult + NSATEM

  do jt=jt1,jt2
    itslot = jt

!== Grab my PE's CCMA (all pools that belong to me) to ROBSU

    CALL setactivedb(dbCCMA)

    iret = 0
    CALL GETDB('MATCHUP_SAT', itype, iret, info, 0, ZINFO, 0, &
                MDIDB, itslot, -1, NSATEM, ictype(jtype))

    CACTIVERETR = ' '
    if (iret == 0 .and. associated(ROBSU)) then
      deallocate(ROBSU)
      nullify(ROBSU)
    endif

!== Grab my PE's ECMA (all pools that belong to me) to ROBHDR

    CALL setactivedb(dbECMA)

    iret = 0
    CALL GETDB('MATCHUP_SAT', itype, iret, info, 0, ZINFO, 0, &
                MDIDB, itslot, -1, NSATEM, ictype(jtype))

    if (iret == 0) CACTIVERETR = 'MATCHUP_SAT'
    CALL matchup_sat()
    if (associated(ROBSU)) then
      deallocate(ROBSU)
      nullify(ROBSU)
    endif
    iret = 0
    CALL PUTDB('MATCHUP_SAT', itype, iret, info, 0, ZINFO, 0)

  enddo

enddo

!== Finishing up

 9999 continue

CALL setactivedb(dbCCMA)
CALL CLOSEDB(.FALSE.)

CALL setactivedb(dbECMA)

if (LD_internal_odb2ecma) then
  CALL storedb(-1)
  ipid = getpid()
  ipools = info_ecma(1)
  imxupd = info_ecma(2)
  CALL to_ecma(ODBMP_myproc, ODBMP_nproc, ipid, ipools, imxupd)
  CALL swapoutdb('*',-1,.FALSE.)
endif

CALL CLOSEDB(.TRUE.)

CONTAINS

SUBROUTINE matchup_hdr()
USE odbsort, only : keysort
implicit none
INTEGER_M :: seqno_Ccma(NROWS_MOBSU,2)
INTEGER_M :: seqno_Ecma(NROWS_MOBHDR,3)
INTEGER_M :: jCcma, jEcma, ikey, icount, jrow, jcol

if (NCOLS_MOBSU /= NCOLS_MOBHDR) then
  CALL abortdb('MATCHUPDB(matchup_hdr)',&
               'No. of CCMA-cols (NCOLS_MOBSU) not equal to no. of ECMA-cols (NCOLS_MOBHDR)',&
               NCOLS_MOBSU)
endif

ikey = 1

do jCcma=1,NROWS_MOBSU
  seqno_Ccma(jCcma,1) = MOBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
             key=ikey, method=1)

do jEcma=1,NROWS_MOBHDR
  seqno_Ecma(jEcma,1) = MOBHDR(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = jEcma
  seqno_Ecma(jEcma,3) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
             key=ikey, method=1)

jEcma = 0
do jCcma=1,NROWS_MOBSU
  INNER: do while (jEcma < NROWS_MOBHDR)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1)) then
      seqno_Ecma(jEcma,3) = seqno_Ccma(jCcma,2)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,3) > 0)
if (icount /= NROWS_MOBSU) then
  CALL abortdb('MATCHUPDB(matchup_hdr)', &
               'The CCMA-row cannot be matched with ECMA-row', &
               NROWS_MOBSU - icount)
endif

do jcol=1,NCOLS_MOBHDR
  if (jcol /= MDBRST .and. jcol /= MDBREV1)  cycle
!-redundant test ==> omitted : if (jcol == MDBONM)  cycle
!OCL NOVREC
  do jrow=1,NROWS_MOBHDR
    jEcma = seqno_Ecma(jrow,2)
    jCcma = seqno_Ecma(jrow,3)
    if (jCcma > 0) then
      MOBHDR(jEcma,jcol) = IOR(MOBHDR(jEcma,jcol), MOBSU(jCcma,jcol))
    endif
  enddo
enddo
END SUBROUTINE matchup_hdr

SUBROUTINE matchup_body()
USE odbsort, only : keysort
implicit none
INTEGER_M :: seqno_Ccma(NROWS_ROBSU,3)
INTEGER_M :: seqno_Ecma(NROWS_ROBODY,4)
INTEGER_M :: jCcma, jEcma, mkeys(2), icount, jrow, jcol

if (NCOLS_ROBSU /= NCOLS_ROBODY) then
  CALL abortdb('MATCHUPDB(matchup_body)',&
               'No. of CCMA-cols (NCOLS_ROBSU) not equal to no. of ECMA-cols (NCOLS_ROBODY)',&
               NCOLS_ROBSU)
endif

mkeys(1) = 1
mkeys(2) = 2

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = ROBSU(jCcma, MDBESQN)
  seqno_Ccma(jCcma,3) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
             multikey=mkeys(1:2), method=1)

do jEcma=1,NROWS_ROBODY
  seqno_Ecma(jEcma,1) = ROBODY(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = ROBODY(jEcma, MDBESQN)
  seqno_Ecma(jEcma,3) = jEcma
  seqno_Ecma(jEcma,4) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
             multikey=mkeys(1:2), method=1)

jEcma = 0
do jCcma=1,NROWS_ROBSU
  INNER: do while (jEcma < NROWS_ROBODY)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1) .AND. &
        seqno_Ccma(jCcma,2) == seqno_Ecma(jEcma,2)) then
      seqno_Ecma(jEcma,4) = seqno_Ccma(jCcma,3)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,4) > 0)
if (icount /= NROWS_ROBSU) then
  CALL abortdb('MATCHUPDB(matchup_body)', &
               'The CCMA-row cannot be matched with ECMA-row', &
               NROWS_ROBSU - icount)
endif

do jcol=1,NCOLS_ROBODY
  if (jcol == MDBONM)  cycle
  if (jcol == MDBESQN) cycle
  if (LDfintraj_ECMA .and. &
      jcol == MDBOMN) cycle ! Already updated in final. traj. of ECMA
!OCL NOVREC
  do jrow=1,NROWS_ROBODY
    jEcma = seqno_Ecma(jrow,3)
    jCcma = seqno_Ecma(jrow,4)
    if (jCcma > 0) then
      z = ROBSU(jCcma,jcol)
      if (abs(z) /= ZMDI) ROBODY(jEcma,jcol) = z
    endif
  enddo
enddo
END SUBROUTINE matchup_body

SUBROUTINE matchup_sat()
USE odbsort, only : keysort
implicit none
INTEGER_M :: seqno_Ccma(NROWS_ROBSU,2)
INTEGER_M :: seqno_Ecma(NROWS_ROBHDR,3)
INTEGER_M :: jCcma, jEcma, ikey, icount, jrow, jcol

if (NCOLS_ROBSU /= NCOLS_ROBHDR) then
  CALL abortdb('MATCHUPDB(matchup_sat)',&
               'No. of CCMA-cols (NCOLS_ROBSU) not equal to no. of ECMA-cols (NCOLS_ROBHDR)',&
               NCOLS_ROBSU)
endif

ikey = 1

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
             key=ikey, method=1)

do jEcma=1,NROWS_ROBHDR
  seqno_Ecma(jEcma,1) = ROBHDR(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = jEcma
  seqno_Ecma(jEcma,3) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
             key=ikey, method=1)

jEcma = 0
do jCcma=1,NROWS_ROBSU
  INNER: do while (jEcma < NROWS_ROBHDR)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1)) then
      seqno_Ecma(jEcma,3) = seqno_Ccma(jCcma,2)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,3) > 0)
if (icount /= NROWS_ROBSU) then
  CALL abortdb('MATCHUPDB(matchup_sat)', &
               'The CCMA-row cannot be matched with ECMA-row', &
               NROWS_ROBSU - icount)
endif

do jcol=1,NCOLS_ROBHDR
  if (jcol == MDBONM)  cycle
!OCL NOVREC
  do jrow=1,NROWS_ROBHDR
    jEcma = seqno_Ecma(jrow,2)
    jCcma = seqno_Ecma(jrow,3)
    if (jCcma > 0) then
      z = ROBSU(jCcma,jcol)
      if (abs(z) /= ZMDI) ROBHDR(jEcma,jcol) = z
    endif
  enddo
enddo
END SUBROUTINE matchup_sat

END SUBROUTINE matchupdb
