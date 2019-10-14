SUBROUTINE matchupdb(num_time_slots, &
 & LDfintraj_ECMA, LD_internal_odb2ecma, LDsink, &
 & knmxupd) 

USE PARKIND1  ,ONLY : JPIM     ,JPRD
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDB
USE YOMCOCTP
USE odbsort, only : keysort
USE odbmp, ONLY : ODBMP_myproc, ODBMP_nproc
USE yomvar, only : NUPTRA
USE YOMCT0, ONLY : LECMWF
USE OML_MOD, ONLY : OML_MAX_THREADS, OML_MY_THREAD
USE odb_module, ONLY : ODB_poolinfo
USE ENKF_MIX, only   : LENKF

implicit none

#include "getactivedb.func.h"

#include "opendb.intfb.h"
#include "setactivedb.intfb.h"
#include "getdb.intfb.h"
#include "putdb.intfb.h"
#include "swapoutdb.intfb.h"
#include "closedb.intfb.h"
#include "abortdb.intfb.h"
#include "obsproc_init.intfb.h"

#include "append_num.h"

INTEGER(KIND=JPIM), external :: isopendb
integer(kind=jpim)           :: iopen

INTEGER(KIND=JPIM), intent(in) :: num_time_slots, knmxupd
logical,   intent(in) :: LDfintraj_ECMA, LD_internal_odb2ecma, LDsink

INTEGER(KIND=JPIM), parameter :: imult = 100
character(len=4) ::  dbCCMA, dbECMA
INTEGER(KIND=JPIM) :: jt, jt1, jt2, itslot, iret, info(2), ictype(1), jtype, itype, ipid
INTEGER(KIND=JPIM) :: info_ccma(2), info_ecma(2), ipools, imxupd, jup, iuptra, iupd
INTEGER(KIND=JPIM) :: ictype_len
INTEGER(KIND=JPIM) :: iprocid_offset, ihdr_min, ihdr_max
INTEGER(KIND=JPIM) :: iobstype, icodetype, isensor, ipoolno, itsl_sensor_len, jj
INTEGER(KIND=JPIM), parameter :: jploc_tsl    = 1
INTEGER(KIND=JPIM), parameter :: jploc_sensor = 2
INTEGER(KIND=JPIM), allocatable :: itsl_sensor(:,:) ! no. of distinct & *active* ATOVS-sensors x 2
REAL(KIND=JPRD) :: ZMDI
character(len=64) ::  CLtblname,cdname
character(len=11) :: CLmatchup_sat
character(len=5) ::  CLmkcmarpl
logical :: LLmkcmarpl, LL_setactivedb_omp_okay, opened_here
INTEGER(KIND=JPIM) :: aDate, aTime, inumt, itsaved
INTEGER(KIND=JPIM) :: ihandle, npools_ecma
REAL(KIND=JPRD) :: ZHOOK_HANDLE, ZHTSL, ZHUPD

#include "openmp_obs.h"

!== Initialize and open databases : 
!   #1 == CCMA (input DB)
!   #2 == ECMA (output DB; to be updated)

IF (LHOOK) CALL DR_HOOK('MATCHUPDB',0,ZHOOK_HANDLE)
call obsproc_init(0)

ZMDI = abs(MDIDB)

dbCCMA = 'CCMA'
dbECMA = 'ECMA'

imxupd = knmxupd

iopen = isopendb(dbECMA)

CALL OPENDB(dbCCMA, 'READONLY', info_ccma, 2)
if ( iopen == 0) then  ! ECMA not open yet i.e. matchup done in traj for ECMWF
  CALL OPENDB(dbECMA,      'OLD', info_ecma, 2)
  opened_here = .TRUE.
else
  opened_here = .FALSE.
  info_ecma(2) = knmxupd
end if

itsaved = it ! Macro "it" defined as "it_" in ifs/common/itdef.h included by ifs/common/openmp_obs.h
inumt = OML_MAX_THREADS()
LL_setactivedb_omp_okay = (inumt > 1) ! NACTIVEDB & CACTIVEDB are now truly OpenMP-aware
LL_setactivedb_omp_okay = .FALSE. ! SS/12-May-2008 : Something dodgy going on prevents from using OpenMP hier

if (.not.LDsink) then
  !-- Is this a makecma replacement run ?
  call codb_getenv('MKCMARPL',CLmkcmarpl)
  LLmkcmarpl = (LECMWF .or. CLmkcmarpl == 'true' .or. CLmkcmarpl == '1')   ! should do this better one day ;-(
else
  LLmkcmarpl = .TRUE. ! Handy for sink-variables
endif

if (LD_internal_odb2ecma .AND. .NOT.LLmkcmarpl) then
  write(0,*)'***Error: to_ecma is now obsolete'
  CALL abortdb('MATCHUPDB','to_ecma is now obsolete',-1)
endif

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

!== Get the lowest "procid@index" from ECMA -- denotes lowest GLOBAL poolno,
!   when running matchup in using patritioned/split ECMA-database.
!   The default for this "iprocid_offset" should be 1 and translates into
!   "$hdr_min" in the matchup queries; i.e. info(1).
!   See more why we do this in query files ../ddl/matchup*.sql
!   and look their WHERE-statement for "paral($pe, target - $hdr_min + 1)"
!   and "1 <= procid - $hdr_min + 1 <= $hdr_max"
!   Also, "$hdr_max" will be used; i.e. info(2). 
!   It denotes the number of pools in output database ECMA, which can be 
!   different from input database CCMA.

iprocid_offset = 1

CALL setactivedb(dbECMA)

ihandle = getactivedb()
npools_ecma = ODB_poolinfo(ihandle)

iret = 0
ipoolno = 1
DO WHILE (ipoolno < npools_ecma .and. iret <= 0)
  CALL GETDB('MATCHUP_PROCID', 0, iret, info, 0, MDIDB, MDIDB, ipoolno, MDIDB, MDIDB, MDIDB)
  if (iret > 0) then
    iprocid_offset = ROBSU(1,MDB_PROCID_AT_INDEX) - ipoolno + 1
  endif
  ipoolno = ipoolno + 1
ENDDO

if (ODBMP_myproc == 1) write(0,*) 'MATCHUPDB: iprocid_offset = ',iprocid_offset
if (ODBMP_myproc == 1) write(0,*) 'MATCHUPDB: npools_ecma    = ',npools_ecma

CALL PUTDB('MATCHUP_PROCID', 0, iret, info, 0)

!== Get ATOVS-sensorlist from CCMA into temporary ROBSU

itsl_sensor_len = 0
if (LLmkcmarpl) then
  CALL setactivedb(dbCCMA)

  iobstype = NSATEM
  icodetype = NGTHRB
  ipoolno = 1
  CALL GETDB('MATCHUP_SENSORLIST', 0, iret, info, 0, MDIDB, -1, -1, iobstype, icodetype, MDIDB) 

  if (iret > 0) then
    itsl_sensor_len = iret
    allocate(itsl_sensor(itsl_sensor_len, 2))
    do jj=1,itsl_sensor_len
      itsl_sensor(jj, jploc_tsl)    = ROBSU(jj, MDB_TSLOT_AT_INDEX)
      itsl_sensor(jj, jploc_sensor) = ROBSU(jj, MDBSSIA)
    enddo
  endif

  CALL PUTDB('MATCHUP_SENSORLIST', 0, iret, info, 0)
endif


!*AF We do both matchup and matchup of sink variables
!*AF if (.not.LDsink) then
 !== Header flags, statuses etc. non-floating point values (and thus ROBSU)

 HDR_LOOP: do jt=jt1,jt2
  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5)') &
    & aDate, aTime, ' : Processing MATCHUP_HDR, timeslot#',jt,' of ',jt2
  endif

 !== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_HDR', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle HDR_LOOP

 !== Grab my PE's ECMA (all pools that belong to me) to ROBHDR

  CALL setactivedb(dbECMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_HDR', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  if (iret == 0) then
    CACTIVERETR = 'MATCHUP_HDR'
    LACTIVERETR = .TRUE.
  endif
  CALL matchup_hdr()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_HDR', 0, iret, info, 0)

 enddo HDR_LOOP

 !== GBRAD contributions
GBRAD_LOOP: do jt=jt1,jt2
  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5)') &
    & aDate, aTime, ' : Processing MATCHUP_GBRAD, timeslot#',jt,' of ',jt2
  endif

 !== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_GBRAD', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle GBRAD_LOOP

 !== Grab my PE's ECMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbECMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_GBRAD', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)

  if (iret == 0) then
    CACTIVERETR = 'MATCHUP_GBRAD'
    LACTIVERETR = .TRUE.
  endif
  CALL matchup_gbrad()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_GBRAD', 0, iret, info, 0)

 enddo GBRAD_LOOP

 !== RAINGG contributions
RAINGG_LOOP: do jt=jt1,jt2
  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5)') &
    & aDate, aTime, ' : Processing MATCHUP_RAINGG, timeslot#',jt,' of ',jt2
  endif

 !== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_RAINGG', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle RAINGG_LOOP

 !== Grab my PE's ECMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbECMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_RAINGG', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)

  if (iret == 0) then
    CACTIVERETR = 'MATCHUP_RAINGG'
    LACTIVERETR = .TRUE.
  endif
  CALL matchup_raingg()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_RAINGG', 0, iret, info, 0)

 enddo RAINGG_LOOP

 !== BODY-contributions

 BODY_LOOP: do jt=jt1,jt2
  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5)') &
    & aDate, aTime, ' : Processing MATCHUP_BODY, timeslot#',jt,' of ',jt2
  endif

 !== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_BODY', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (jt == jt2) then
    cdname = '@body'
    CALL swapoutdb(cdname, -1, .FALSE.)
  endif

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle BODY_LOOP

 !== Grab my PE's ECMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbECMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_BODY', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  if (iret == 0) then
    CACTIVERETR = 'MATCHUP_BODY'
    LACTIVERETR = .TRUE.
  endif
  CALL matchup_body()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_BODY', 0, iret, info, 0)

 enddo BODY_LOOP

 !== ALLSKY_BODY contributions
ALLSKY_BODY_LOOP: do jt=jt1,jt2
  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5)') &
    & aDate, aTime, ' : Processing MATCHUP_ALLSKY_BODY, timeslot#',jt,' of ',jt2
  endif

 !== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_ALLSKY_BODY', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (jt == jt2) then
    cdname = '@allsky_body'
    CALL swapoutdb(cdname, -1, .FALSE.)
  endif

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle ALLSKY_BODY_LOOP

 !== Grab my PE's ECMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbECMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_ALLSKY_BODY', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)

  if (iret == 0) then
    CACTIVERETR = 'MATCHUP_ALLSKY_BODY'
    LACTIVERETR = .TRUE.
  endif
  CALL matchup_allsky_body()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_ALLSKY_BODY', 0, iret, info, 0)

 enddo ALLSKY_BODY_LOOP

 !== AEOLUS_L2C contributions

AEOLUS_L2C_LOOP: do jt=jt1,jt2
  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5)') &
    & aDate, aTime, ' : Processing MATCHUP_AEOLUS_L2C, timeslot#',jt,' of ',jt2
  endif

 !== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
<<<<<<< HEAD:src/odb/cma2odb/matchupdb.F90
  CALL GETDB('MATCHUP_AEOLUS_L2C', 0, iret, info, 2, ZINFO, 0, &
   & MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)
=======
  CALL GETDB('MATCHUP_AEOLUS_L2C', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/matchupdb.F90

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (jt == jt2) then
    cdname = '@aeolus_l2c'
    CALL swapoutdb(cdname, -1, .FALSE.)
  endif

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle AEOLUS_L2C_LOOP

 !== Grab my PE's ECMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbECMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
<<<<<<< HEAD:src/odb/cma2odb/matchupdb.F90
  CALL GETDB('MATCHUP_AEOLUS_L2C', 0, iret, info, 2, ZINFO, 0, &
   & MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)
=======
  CALL GETDB('MATCHUP_AEOLUS_L2C', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/matchupdb.F90

  if (iret == 0) then
    CACTIVERETR = 'MATCHUP_AEOLUS_L2C'
    LACTIVERETR = .TRUE.
  endif
  CALL matchup_aeolus_l2c()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
<<<<<<< HEAD:src/odb/cma2odb/matchupdb.F90
  CALL PUTDB('MATCHUP_AEOLUS_L2C', 0, iret, info, 0, ZINFO, 0)

 enddo AEOLUS_L2C_LOOP


=======
  CALL PUTDB('MATCHUP_AEOLUS_L2C', 0, iret, info, 0)

 enddo AEOLUS_L2C_LOOP

 
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/matchupdb.F90
 !== UPDATE-table(s) contributions

 iupd = imxupd

!$OMP PARALLEL PRIVATE(ZHUPD,jup,jt,itslot,info,iret,CLtblname,aDate,aTime,it_) IF (LL_setactivedb_omp_okay)
 IF (LHOOK) CALL DR_HOOK('MATCHUP_UPDATE>OMP',0,ZHUPD)
!$OMP DO SCHEDULE(STATIC,1)
 UPD_LOOP: do jup=1,iupd
  it = OML_MY_THREAD()
 TIME_UPD_LOOP: do jt=jt1,jt2
  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5,a,i5,a,i5,a,i3)') &
    & aDate, aTime, ' : Processing MATCHUP_UPDATE, timeslot#',jt,' of ',jt2,&
    &               ', update#',jup,' of ',iupd,' ; thread-id = ',it
  endif

 !== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_UPDATE', jup, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

  if (.not.LL_setactivedb_omp_okay) then
    if (jt == jt2) then
      CALL append_num(CLtblname, '@update_', jup)
      CALL swapoutdb(CLtblname, -1, .FALSE.)
    endif
  endif

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle TIME_UPD_LOOP

 !== Grab my PE's ECMA (all pools that belong to me) to ROBODY

  CALL setactivedb(dbECMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_UPDATE', jup, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB)

  if (iret == 0) then
    CACTIVERETR = 'MATCHUP_UPDATE'
    LACTIVERETR = .TRUE.
  endif
  CALL matchup_update()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_UPDATE', jup, iret, info, 0)

 enddo TIME_UPD_LOOP
 enddo UPD_LOOP
!$OMP END DO
 IF (LHOOK) CALL DR_HOOK('MATCHUP_UPDATE>OMP',1,ZHUPD)
!$OMP END PARALLEL

 it = itsaved

!== HPRIOR-contributions
 IF(LENKF) THEN
 HPRIOR_LOOP: do jt=jt1,jt2
  itslot = jt
  if (ODBMP_myproc == 1) then
    CALL cODB_datetime(aDate, aTime)
    write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5)') &
    & aDate, aTime, ' : Processing MATCHUP_HPRIOR, timeslot#',jt,' of ',jt2
  endif

 !== Grab my PE's CCMA (all pools that belong to me) to ROBSU

  CALL setactivedb(dbCCMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_HPRIOR', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  CACTIVERETR = ' '
  LACTIVERETR = .FALSE.

!!$  if (jt == jt2) then
!!$    cdname = '@hprior'
!!$    CALL swapoutdb(cdname, -1, .FALSE.)
!!$  endif

  if (iret == 0 .and. associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif

  if (iret == 0) cycle HPRIOR_LOOP

 !== Grab my PE's ECMA (all pools that belong to me) to ROHPRIOR

  CALL setactivedb(dbECMA)

  iret = 0
  info(1) = iprocid_offset
  info(2) = npools_ecma
  CALL GETDB('MATCHUP_HPRIOR', 0, iret, info, 2, MDIDB, itslot, -1, MDIDB, MDIDB, MDIDB) 

  if (iret == 0) then
    CACTIVERETR = 'MATCHUP_HPRIOR'
    LACTIVERETR = .TRUE.
  endif
  CALL matchup_hprior()
  if (associated(ROBSU)) then
    deallocate(ROBSU)
    nullify(ROBSU)
  endif
  iret = 0
  CALL PUTDB('MATCHUP_HPRIOR', 0, iret, info, 0)

 enddo HPRIOR_LOOP
!*AF endif ! if (.not.LDsink) then ...
ENDIF
!== The update-dependent skin temperatures

if (LDsink) then
  CLmatchup_sat = 'MATCHUPSINK'
else
  CLmatchup_sat = 'MATCHUP_SAT'
endif

if (LDsink .and. itsl_sensor_len == 0) goto 9999 ! Nothing else to do
if (LLmkcmarpl) then ! Ok, for LDsink == .TRUE., too
 ! new-way : sweep over *active* ATOVS (tslot,sensor)-pairs found from CCMA
  iobstype = NSATEM
  icodetype = NGTHRB
  itype = icodetype * imult + iobstype

!$OMP PARALLEL PRIVATE(ZHTSL,jj,itslot,isensor,iret,info,aDate,aTime,it_) IF (LL_setactivedb_omp_okay)
  IF (LHOOK) CALL DR_HOOK(CLmatchup_sat//'>OMP',0,ZHTSL)
!$OMP DO SCHEDULE(STATIC,1)
  TSL_SENSOR_LOOP: do jj=1,itsl_sensor_len
    it = OML_MY_THREAD()

    itslot  = itsl_sensor(jj, jploc_tsl)
    isensor = itsl_sensor(jj, jploc_sensor)

    if (ODBMP_myproc == 1) then
      CALL cODB_datetime(aDate, aTime)
      write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5,a,i5,a,i3)') &
      & aDate, aTime, ' : Processing '//CLmatchup_sat//' [new], timeslot#',itslot, &
      &               ', itype#',itype, ', sensor=',isensor,' ; thread-id = ',it
    endif

!== Grab my PE's CCMA (all pools that belong to me) to ROBSU

    CALL setactivedb(dbCCMA)

    iret = 0
    info(1) = iprocid_offset
    info(2) = npools_ecma
    CALL GETDB(CLmatchup_sat, itype, iret, info, 2, MDIDB, itslot, -1, iobstype, icodetype, isensor) 

    CACTIVERETR = ' '
    LACTIVERETR = .FALSE.
    if (iret == 0 .and. associated(ROBSU)) then
      deallocate(ROBSU)
      nullify(ROBSU)
    endif

    if (iret == 0) cycle TSL_SENSOR_LOOP

!== Grab my PE's ECMA (all pools that belong to me) to ROBHDR

    CALL setactivedb(dbECMA)

    iret = 0
    info(1) = iprocid_offset
    info(2) = npools_ecma
    CALL GETDB(CLmatchup_sat, itype, iret, info, 2, MDIDB, itslot, -1, iobstype, icodetype, isensor) 

    if (iret == 0) then
      CACTIVERETR = CLmatchup_sat
      LACTIVERETR = .TRUE.
    endif
    CALL matchup_sat()
    if (associated(ROBSU)) then
      deallocate(ROBSU)
      nullify(ROBSU)
    endif
    iret = 0
    CALL PUTDB(CLmatchup_sat, itype, iret, info, 0)

  enddo TSL_SENSOR_LOOP
!$OMP END DO
  IF (LHOOK) CALL DR_HOOK(CLmatchup_sat//'>OMP',1,ZHTSL)
!$OMP END PARALLEL

  it = itsaved

else 
 ! old-way

 ictype(1) = NGTHRB 
 ictype_len = size(ictype)

 SATTYPE_LOOP: do jtype=1,ictype_len
  itype=ictype(jtype)* imult + NSATEM

  TIME_SATTYPE_LOOP: do jt=jt1,jt2
    itslot = jt

    if (ODBMP_myproc == 1) then
      CALL cODB_datetime(aDate, aTime)
      write(0,'(1x,i8.8,1x,i6.6,a,i5,a,i5,a,i5)') &
      & aDate, aTime, ' : Processing '//CLmatchup_sat//' [old], timeslot#',jt,' of ',jt2,&
      &               ', itype#',itype
    endif


!== Grab my PE's CCMA (all pools that belong to me) to ROBSU

    CALL setactivedb(dbCCMA)

    iret = 0
    info(1) = iprocid_offset
    info(2) = npools_ecma
    CALL GETDB(CLmatchup_sat, itype, iret, info, 2, MDIDB, itslot, -1, NSATEM, ictype(jtype), -1)

    CACTIVERETR = ' '
    LACTIVERETR = .FALSE.
    if (iret == 0 .and. associated(ROBSU)) then
      deallocate(ROBSU)
      nullify(ROBSU)
    endif

    if (iret == 0) cycle TIME_SATTYPE_LOOP

!== Grab my PE's ECMA (all pools that belong to me) to ROBHDR

    CALL setactivedb(dbECMA)

    iret = 0
    info(1) = iprocid_offset
    info(2) = npools_ecma
    CALL GETDB(CLmatchup_sat, itype, iret, info, 2, MDIDB, itslot, -1, NSATEM, ictype(jtype), -1)

    if (iret == 0) then
      CACTIVERETR = CLmatchup_sat
      LACTIVERETR = .TRUE.
    endif
    CALL matchup_sat()
    if (associated(ROBSU)) then
      deallocate(ROBSU)
      nullify(ROBSU)
    endif
    iret = 0
    CALL PUTDB(CLmatchup_sat, itype, iret, info, 0)

  enddo TIME_SATTYPE_LOOP
 enddo SATTYPE_LOOP
endif ! if (LLmkcmarpl .AND. itsl_sensor_len > 0) then ... else ...

!== Finishing up

 9999 continue

if (ODBMP_myproc == 1) then
  CALL cODB_datetime(aDate, aTime)
  write(0,'(1x,i8.8,1x,i6.6,a)') &
  & aDate, aTime, ' : MATCHUP processing finished.'
endif

CALL setactivedb(dbCCMA)
CALL CLOSEDB(.FALSE.)

CALL setactivedb(dbECMA)
if (opened_here) then
  CALL CLOSEDB(.TRUE.)
end if

!== Restore non-translator (or whatever was previous) mode
NUPTRA = iuptra

if (allocated(itsl_sensor)) deallocate(itsl_sensor)
IF (LHOOK) CALL DR_HOOK('MATCHUPDB',1,ZHOOK_HANDLE)

CONTAINS

SUBROUTINE matchup_hdr()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,2)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBHDR,3)
INTEGER(KIND=JPIM) :: jCcma, jEcma, ikey, icount, jrow, jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MATCHUP_HDR',0,ZHOOK_HANDLE)
ikey = 1

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & key=ikey) 

do jEcma=1,NROWS_ROBHDR
  seqno_Ecma(jEcma,1) = ROBHDR(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = jEcma
  seqno_Ecma(jEcma,3) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & key=ikey) 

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
!if (icount /= NROWS_ROBSU) then
!  write(0,*) ODBMP_myproc,' : MATCHUP_HDR : jt, icount, NROWS_ROBSU, NROWS_ROBHDR=',&
!        &                                   jt, icount, NROWS_ROBSU, NROWS_ROBHDR
!  CALL abortdb('MATCHUPDB(matchup_hdr)', &
!   & 'The CCMA-row cannot be matched up with ECMA-row', &
!   & NROWS_ROBSU - icount) 
!endif

do jcol=1,NCOLS_ROBHDR
  if (jcol == MDBRST .or. jcol == MDBREV1) then
!OCL NOVREC
    do jrow=1,NROWS_ROBHDR
      jEcma = seqno_Ecma(jrow,2)
      jCcma = seqno_Ecma(jrow,3)
      if (jCcma > 0) then
        ROBHDR(jEcma,jcol) = IOR(int(ROBHDR(jEcma,jcol)), int(ROBSU(jCcma,jcol)))
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('MATCHUP_HDR',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_hdr

SUBROUTINE matchup_gbrad()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,2)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBHDR,3)
INTEGER(KIND=JPIM) :: jCcma, jEcma, ikey, icount, jrow, jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MATCHUP_GBRAD',0,ZHOOK_HANDLE)
ikey = 1

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & key=ikey) 

do jEcma=1,NROWS_ROBHDR
  seqno_Ecma(jEcma,1) = ROBHDR(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = jEcma
  seqno_Ecma(jEcma,3) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & key=ikey) 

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

do jcol=1,NCOLS_ROBHDR
!*AF Change to allow matchup of any ODB columns except seqno
!*AF Be careful to have only bitfield as we ior
  if (jcol /= MDBONM) then
!            seqno@hdr             
!OCL NOVREC
    do jrow=1,NROWS_ROBHDR
      jEcma = seqno_Ecma(jrow,2)
      jCcma = seqno_Ecma(jrow,3)
      if (jCcma > 0) then
        ROBHDR(jEcma,jcol) = IOR(int(ROBHDR(jEcma,jcol)), int(ROBSU(jCcma,jcol)))
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('MATCHUP_GBRAD',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_gbrad

SUBROUTINE matchup_raingg()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,2)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBHDR,3)
INTEGER(KIND=JPIM) :: jCcma, jEcma, ikey, icount, jrow, jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MATCHUP_RAINGG',0,ZHOOK_HANDLE)
ikey = 1

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & key=ikey) 

do jEcma=1,NROWS_ROBHDR
  seqno_Ecma(jEcma,1) = ROBHDR(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = jEcma
  seqno_Ecma(jEcma,3) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & key=ikey) 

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

do jcol=1,NCOLS_ROBHDR
!*AF Change to allow matchup of any ODB columns except seqno
!*AF Be careful to have only bitfield as we ior
  if (jcol /= MDBONM) then
!            seqno@hdr             
!OCL NOVREC
    do jrow=1,NROWS_ROBHDR
      jEcma = seqno_Ecma(jrow,2)
      jCcma = seqno_Ecma(jrow,3)
      if (jCcma > 0) then
        ROBHDR(jEcma,jcol) = IOR(int(ROBHDR(jEcma,jcol)), int(ROBSU(jCcma,jcol)))
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('MATCHUP_RAINGG',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_raingg

SUBROUTINE matchup_allsky_body()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,3)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBODY,4)
INTEGER(KIND=JPIM) :: jCcma, jEcma, mkeys(2), icount, jrow, jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE, Z

IF (LHOOK) CALL DR_HOOK('MATCHUP_ALLSKY_BODY',0,ZHOOK_HANDLE)
mkeys(1) = 1
mkeys(2) = 2

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = ROBSU(jCcma, MDBESQN)
  seqno_Ccma(jCcma,3) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & multikey=mkeys(1:2)) 

do jEcma=1,NROWS_ROBODY
  seqno_Ecma(jEcma,1) = ROBODY(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = ROBODY(jEcma, MDBESQN)
  seqno_Ecma(jEcma,3) = jEcma
  seqno_Ecma(jEcma,4) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & multikey=mkeys(1:2)) 

jEcma = 0
do jCcma=1,NROWS_ROBSU
  INNER: do while (jEcma < NROWS_ROBODY)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1) .AND. &
       & seqno_Ccma(jCcma,2) == seqno_Ecma(jEcma,2)) then 
      seqno_Ecma(jEcma,4) = seqno_Ccma(jCcma,3)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,4) > 0)
!if (icount /= NROWS_ROBSU) then
!  write(0,*) ODBMP_myproc,' : MATCHUP_BODY : jt, icount, NROWS_ROBSU, NROWS_ROBODY=',&
!        &                                    jt, icount, NROWS_ROBSU, NROWS_ROBODY
!  CALL abortdb('MATCHUPDB(matchup_body)', &
!   & 'The CCMA-row cannot be matched up with ECMA-row', &
!   & NROWS_ROBSU - icount) 
!endif

do jcol=1,NCOLS_ROBODY
!*AF Change to allow matchup of any ODB columns except seqno and entryno
!*AF Be careful to have only bitfield as we ior
  if (jcol /= MDBONM .and. jcol /= MDBESQN) then
!            seqno@hdr        entryno@body          
!OCL NOVREC
    do jrow=1,NROWS_ROBODY
      jEcma = seqno_Ecma(jrow,3)
      jCcma = seqno_Ecma(jrow,4)
      if (jCcma > 0) then
        ROBODY(jEcma,jcol) = IOR(int(ROBODY(jEcma,jcol)), int(ROBSU(jCcma,jcol)))
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('MATCHUP_ALLSKY_BODY',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_allsky_body

SUBROUTINE matchup_aeolus_l2c()
<<<<<<< HEAD:src/odb/cma2odb/matchupdb.F90
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,3)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBODY,4)
INTEGER(KIND=JPIM) :: jCcma, jEcma, mkeys(2), icount, jrow, jcol
REAL(KIND=JPRB) :: ZHOOK_HANDLE, Z

IF (LHOOK) CALL DR_HOOK('MATCHUP_AEOLUS_L2C',0,ZHOOK_HANDLE)
mkeys(1) = 1
mkeys(2) = 2

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM) ! seqno
  seqno_Ccma(jCcma,2) = ROBSU(jCcma, MDBESQN)! entryno
  seqno_Ccma(jCcma,3) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & multikey=mkeys(1:2)) 

do jEcma=1,NROWS_ROBODY
  seqno_Ecma(jEcma,1) = ROBODY(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = ROBODY(jEcma, MDBESQN)
  seqno_Ecma(jEcma,3) = jEcma
  seqno_Ecma(jEcma,4) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & multikey=mkeys(1:2)) 

jEcma = 0
do jCcma=1,NROWS_ROBSU
  INNER: do while (jEcma < NROWS_ROBODY)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1) .AND. &
       & seqno_Ccma(jCcma,2) == seqno_Ecma(jEcma,2)) then 
      seqno_Ecma(jEcma,4) = seqno_Ccma(jCcma,3)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,4) > 0)

do jcol=1,NCOLS_ROBODY
!*AF Change to allow matchup of any ODB columns except seqno and entryno
!*AF Be careful to have only bitfield as we ior
  if (jcol /= MDBONM .and. jcol /= MDBESQN) then
!    seqno@hdr        entryno@body          
!OCL NOVREC
    do jrow=1,NROWS_ROBODY
      jEcma = seqno_Ecma(jrow,3)
      jCcma = seqno_Ecma(jrow,4)
      if (jCcma > 0) then
        ROBODY(jEcma,jcol) = ROBSU(jCcma,jcol)
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('MATCHUP_AEOLUS_L2C',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_aeolus_l2c


SUBROUTINE matchup_body()
=======
>>>>>>> mf-CY46T1_bf.02:src/arpifs/cma2odb/matchupdb.F90
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,3)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBODY,4)
INTEGER(KIND=JPIM) :: jCcma, jEcma, mkeys(2), icount, jrow, jcol
REAL(KIND=JPRB) :: ZHOOK_HANDLE, Z

IF (LHOOK) CALL DR_HOOK('MATCHUP_AEOLUS_L2C',0,ZHOOK_HANDLE)
mkeys(1) = 1
mkeys(2) = 2

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM) ! seqno
  seqno_Ccma(jCcma,2) = ROBSU(jCcma, MDBESQN)! entryno
  seqno_Ccma(jCcma,3) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & multikey=mkeys(1:2)) 

do jEcma=1,NROWS_ROBODY
  seqno_Ecma(jEcma,1) = ROBODY(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = ROBODY(jEcma, MDBESQN)
  seqno_Ecma(jEcma,3) = jEcma
  seqno_Ecma(jEcma,4) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & multikey=mkeys(1:2)) 

jEcma = 0
do jCcma=1,NROWS_ROBSU
  INNER: do while (jEcma < NROWS_ROBODY)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1) .AND. &
       & seqno_Ccma(jCcma,2) == seqno_Ecma(jEcma,2)) then 
      seqno_Ecma(jEcma,4) = seqno_Ccma(jCcma,3)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,4) > 0)

do jcol=1,NCOLS_ROBODY
!*AF Change to allow matchup of any ODB columns except seqno and entryno
!*AF Be careful to have only bitfield as we ior
  if (jcol /= MDBONM .and. jcol /= MDBESQN) then
!    seqno@hdr        entryno@body          
!OCL NOVREC
    do jrow=1,NROWS_ROBODY
      jEcma = seqno_Ecma(jrow,3)
      jCcma = seqno_Ecma(jrow,4)
      if (jCcma > 0) then
        ROBODY(jEcma,jcol) = ROBSU(jCcma,jcol)
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('MATCHUP_AEOLUS_L2C',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_aeolus_l2c



SUBROUTINE matchup_body()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,3)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBODY,4)
INTEGER(KIND=JPIM) :: jCcma, jEcma, mkeys(2), icount, jrow, jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE, Z

IF (LHOOK) CALL DR_HOOK('MATCHUP_BODY',0,ZHOOK_HANDLE)
mkeys(1) = 1
mkeys(2) = 2

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = ROBSU(jCcma, MDBESQN)
  seqno_Ccma(jCcma,3) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & multikey=mkeys(1:2)) 

do jEcma=1,NROWS_ROBODY
  seqno_Ecma(jEcma,1) = ROBODY(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = ROBODY(jEcma, MDBESQN)
  seqno_Ecma(jEcma,3) = jEcma
  seqno_Ecma(jEcma,4) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & multikey=mkeys(1:2)) 

jEcma = 0
do jCcma=1,NROWS_ROBSU
  INNER: do while (jEcma < NROWS_ROBODY)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1) .AND. &
       & seqno_Ccma(jCcma,2) == seqno_Ecma(jEcma,2)) then 
      seqno_Ecma(jEcma,4) = seqno_Ccma(jCcma,3)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,4) > 0)
!if (icount /= NROWS_ROBSU) then
!  write(0,*) ODBMP_myproc,' : MATCHUP_BODY : jt, icount, NROWS_ROBSU, NROWS_ROBODY=',&
!        &                                    jt, icount, NROWS_ROBSU, NROWS_ROBODY
!  CALL abortdb('MATCHUPDB(matchup_body)', &
!   & 'The CCMA-row cannot be matched up with ECMA-row', &
!   & NROWS_ROBSU - icount) 
!endif

do jcol=1,NCOLS_ROBODY
  if (.not.LDfintraj_ECMA .and. jcol == MDBOMN) then
! Update only if final. traj. was NOT been run with ECMA, but CCMA
!OCL NOVREC
    do jrow=1,NROWS_ROBODY
      jEcma = seqno_Ecma(jrow,3)
      jCcma = seqno_Ecma(jrow,4)
      if (jCcma > 0) then
        z = ROBSU(jCcma,jcol)
        if (abs(z) /= ZMDI) ROBODY(jEcma,jcol) = z
      endif
    enddo
!*AF Change to allow matchup of any ODB columns except seqno and entryno
!*AF Be careful to have only bitfield as we ior
  else if (jcol /= MDBONM .and. jcol /= MDBESQN .and. jcol /= MDBASO .and. jcol /= MDBFOE .and. jcol /= MDB_QC_PGE) then
!                  seqno@hdr        entryno@body       an_sens_obs       final_obs_error           qc_pge
!OCL NOVREC
    do jrow=1,NROWS_ROBODY
      jEcma = seqno_Ecma(jrow,3)
      jCcma = seqno_Ecma(jrow,4)
      if (jCcma > 0) then
        ROBODY(jEcma,jcol) = IOR(int(ROBODY(jEcma,jcol)), int(ROBSU(jCcma,jcol)))
      endif
    enddo
  else 
!*AF to matchup i.e. save from CCMA to ECMA an_sens_obs
!OCL NOVREC
    do jrow=1,NROWS_ROBODY
      jEcma = seqno_Ecma(jrow,3)
      jCcma = seqno_Ecma(jrow,4)
      if (jCcma > 0) then
        ROBODY(jEcma,jcol) = ROBSU(jCcma,jcol)
      endif
    enddo
  endif
enddo
IF (LHOOK) CALL DR_HOOK('MATCHUP_BODY',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_body


SUBROUTINE matchup_update()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,3)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBODY,4)
INTEGER(KIND=JPIM) :: jCcma, jEcma, mkeys(2), icount, jrow, jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE, Z

IF (LHOOK) CALL DR_HOOK('MATCHUP_UPDATE',0,ZHOOK_HANDLE)
mkeys(1) = 1
mkeys(2) = 2

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = ROBSU(jCcma, MDBESQN)
  seqno_Ccma(jCcma,3) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & multikey=mkeys(1:2)) 

do jEcma=1,NROWS_ROBODY
  seqno_Ecma(jEcma,1) = ROBODY(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = ROBODY(jEcma, MDBESQN)
  seqno_Ecma(jEcma,3) = jEcma
  seqno_Ecma(jEcma,4) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & multikey=mkeys(1:2)) 

jEcma = 0
do jCcma=1,NROWS_ROBSU
  INNER: do while (jEcma < NROWS_ROBODY)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1) .AND. &
       & seqno_Ccma(jCcma,2) == seqno_Ecma(jEcma,2)) then 
      seqno_Ecma(jEcma,4) = seqno_Ccma(jCcma,3)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,4) > 0)
!if (icount /= NROWS_ROBSU) then
!  write(0,*) ODBMP_myproc,' : MATCHUP_UPDATE : jup, jt, icount, NROWS_ROBSU, NROWS_ROBODY=',&
!        &                                      jup, jt, icount, NROWS_ROBSU, NROWS_ROBODY
!  CALL abortdb('MATCHUPDB(matchup_update)', &
!   & 'The CCMA-row cannot be matched up with ECMA-row', &
!   & NROWS_ROBSU - icount) 
!endif

do jcol=1,NCOLS_ROBODY
  if (jcol == MDBONM)  cycle
  if (jcol == MDBESQN) cycle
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
IF (LHOOK) CALL DR_HOOK('MATCHUP_UPDATE',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_update

SUBROUTINE matchup_hprior()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,3)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBODY,4)
INTEGER(KIND=JPIM) :: jCcma, jEcma, mkeys(2), icount, jrow, jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE, Z

IF (LHOOK) CALL DR_HOOK('MATCHUP_HPRIOR',0,ZHOOK_HANDLE)
mkeys(1) = 1
mkeys(2) = 2

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = ROBSU(jCcma, MDBESQN)
  seqno_Ccma(jCcma,3) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & multikey=mkeys(1:2)) 

do jEcma=1,NROWS_ROBODY
  seqno_Ecma(jEcma,1) = ROBODY(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = ROBODY(jEcma, MDBESQN)
  seqno_Ecma(jEcma,3) = jEcma
  seqno_Ecma(jEcma,4) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & multikey=mkeys(1:2)) 

jEcma = 0
do jCcma=1,NROWS_ROBSU
  INNER: do while (jEcma < NROWS_ROBODY)
    jEcma = jEcma + 1
    if (seqno_Ccma(jCcma,1) == seqno_Ecma(jEcma,1) .AND. &
       & seqno_Ccma(jCcma,2) == seqno_Ecma(jEcma,2)) then 
      seqno_Ecma(jEcma,4) = seqno_Ccma(jCcma,3)
      exit INNER
    endif
  enddo INNER
enddo

icount = count(seqno_Ecma(:,4) > 0)
!if (icount /= NROWS_ROBSU) then
!  write(0,*) ODBMP_myproc,' : MATCHUP_HPRIOR : jup, jt, icount, NROWS_ROBSU, NROWS_ROBODY=',&
!        &                                      jup, jt, icount, NROWS_ROBSU, NROWS_ROBODY
!  CALL abortdb('MATCHUPDB(matchup_hprior)', &
!   & 'The CCMA-row cannot be matched up with ECMA-row', &
!   & NROWS_ROBSU - icount) 
!endif

do jcol=1,NCOLS_ROBODY
  if (jcol == MDBONM)  cycle
  if (jcol == MDBESQN) cycle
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
IF (LHOOK) CALL DR_HOOK('MATCHUP_HPRIOR',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_hprior

SUBROUTINE matchup_sat()
implicit none
INTEGER(KIND=JPIM) :: seqno_Ccma(NROWS_ROBSU,2)
INTEGER(KIND=JPIM) :: seqno_Ecma(NROWS_ROBHDR,3)
INTEGER(KIND=JPIM) :: jCcma, jEcma, ikey, icount, jrow, jcol
REAL(KIND=JPRD) :: ZHOOK_HANDLE, Z

IF (LHOOK) CALL DR_HOOK('MATCHUP_SAT',0,ZHOOK_HANDLE)
ikey = 1

do jCcma=1,NROWS_ROBSU
  seqno_Ccma(jCcma,1) = ROBSU(jCcma, MDBONM)
  seqno_Ccma(jCcma,2) = jCcma
enddo

CALL keysort(iret, seqno_Ccma, size(seqno_Ccma,dim=1), &
 & key=ikey) 

do jEcma=1,NROWS_ROBHDR
  seqno_Ecma(jEcma,1) = ROBHDR(jEcma, MDBONM)
  seqno_Ecma(jEcma,2) = jEcma
  seqno_Ecma(jEcma,3) = 0
enddo

CALL keysort(iret, seqno_Ecma, size(seqno_Ecma,dim=1), &
 & key=ikey) 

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
!if (icount /= NROWS_ROBSU) then
!  write(0,*) ODBMP_myproc,' : MATCHUP_SAT : jt, icount, NROWS_ROBSU, NROWS_ROBHDR=',&
!        &                                   jt, icount, NROWS_ROBSU, NROWS_ROBHDR
!  CALL abortdb('MATCHUPDB(matchup_sat)', &
!   & 'The CCMA-row cannot be matched up with ECMA-row', &
!   & NROWS_ROBSU - icount) 
!endif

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
IF (LHOOK) CALL DR_HOOK('MATCHUP_SAT',1,ZHOOK_HANDLE)
END SUBROUTINE matchup_sat

#include "openmp_obs_undef.h"

END SUBROUTINE matchupdb
