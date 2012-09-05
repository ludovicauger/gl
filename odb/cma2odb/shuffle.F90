SUBROUTINE shuffle(myproc, nproc, pid)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
use mpl_module
USE yomdb
USE parcma, only : JPMXUP
USE yomct0, only : LECMWF
USE yomcma
USE YOMVAR, ONLY : LMONITOR_OBSTATFC

!== This program will, depending on given parameters,
!   shuffle observations across processors to obtain
!   better load balance in subsequent obs. calculations

!   Works for ECMASCR  ==> ECMA (all obs.)
!             ECMA     ==> CCMA (only active obs.)
!             CCMA     ==> ECMA (matchup)
!             CCMA     ==> ECMA (matchup, -s : sink variables only [atovs_pred])
!             ECMA     ==> CCMA (reverse matchup ; if option -m given)
!             ECMA     ==> ECMA    (mergeodb of bufr2odb)
!             ECMASCR  ==> ECMASCR (mergeodb of bufr2odb)

!  If -M (Mandalay) option given, then open input databases
!  here in READONLY mode

!  R. El Khatib 21-Jan-2011 Env.variable TO_ODB_FULL=1 <=> force the selection
!  of all observations in shuffle ECMA->CCMA

implicit none
INTERFACE
#include "abortdb.h"
#include "shuffle_odb.h"
#include "opendb.h"
#include "setactivedb.h"
#include "closedb.h"
#include "matchupdb.h"
#include "revmatchupdb.h"
END INTERFACE
INTEGER(KIND=JPIM), intent(in) :: myproc, nproc, pid
INTEGER(KIND=JPIM) :: nproca, nprocb, log_io
character(len=20) ::  inbase, outbase
character(len=10) ::  cbasetime
character(len=4) ::  cfintraj
INTEGER(KIND=JPIM) :: basedate, basetime
INTEGER(KIND=JPIM) :: lmargin, rmargin, numtsl, mxup_traj
INTEGER(KIND=JPIM) :: numargs, j, rc, errflg
logical :: LLscreen, LLminim, LLmatchup, LLfintraj_ECMA, LLmandalay, LLinit_odb_tables
logical :: LLinputdb_writable, LL_internal_odb2ecma
logical :: LLswapout, LLbufr2odb, LLrevmatchup, LLsink, LLIFS
character(len=256) :: env, arg
INTEGER(KIND=JPIM) :: info(2), iresupd
INTEGER(KIND=JPIM) :: iWTMETHOD, inumsubwin         ! AF [31/10/2008] inumsubwin - number of subwindows
INTEGER(KIND=JPIM) :: iobs_averaged
logical :: LL_fulldb  ! =.T. <=> force selection of all observations in shuffle ECMA->CCMA
logical :: LLWTINDEP, LLWTREMAP, LLignore_timeslots
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-- Initialize

IF (LHOOK) CALL DR_HOOK('SHUFFLE',0,ZHOOK_HANDLE)
errflg = 0
nproca = nproc
nprocb = 1
inbase = 'none'
outbase = 'none'
cbasetime = '0000000000' ; basetime=0 ! Invalid basetime
lmargin = -180
rmargin = +180
numtsl = -1 ! Means: not defined
cfintraj = 'ECMA'
LLmandalay=.FALSE.
mxup_traj = -1 ! Means: not defined
call codb_getenv('MXUP_TRAJ',env)
if (env /= ' ') read(env,*) mxup_traj ! a better initial value
LL_internal_odb2ecma = .FALSE.
iwtmethod = 107
LLWTINDEP = .TRUE.
LLWTREMAP = .FALSE.
LLignore_timeslots = .FALSE.
basedate=0
LLrevmatchup = .FALSE.
LLsink = .FALSE.
LLinit_odb_tables=.FALSE.

numargs = MPL_iargc()
do j=1,numargs
  call MPL_getarg(j,arg)
  if (arg(1:2) == '-i') then
    inbase = arg(3:)
  else if (arg(1:2) == '-o') then
    outbase = arg(3:)
  else if (arg(1:2) == '-r') then
    LLWTREMAP = .true.
  else if (arg(1:2) == '-a') then
    read(arg(3:),*,err=99,end=99) nproca
  else if (arg(1:2) == '-b') then
    read(arg(3:),*,err=99,end=99) nprocb
  else if (arg(1:2) == '-B') then
    cbasetime = arg(2+1:2+10) ! Extract YYYYMMDDHH only
    read(cbasetime(1:8),*,err=99,end=99) basedate
    read(cbasetime(9:10),*,err=99,end=99) basetime
    basetime = 10000 * basetime  ! HH ==> HHmmss i.e. HH0000
  else if (arg(1:2) == '-L') then
    read(arg(3:),*,err=99,end=99) lmargin
  else if (arg(1:2) == '-R') then
    read(arg(3:),*,err=99,end=99) rmargin
  else if (arg(1:2) == '-T') then
    read(arg(3:),*,err=99,end=99) numtsl
  else if (arg(1:2) == '-F') then
    cfintraj = arg(3:)
  else if (arg(1:2) == '-M') then
    LLmandalay=.TRUE.
  else if (arg(1:2) == '-m') then
    LLrevmatchup=.TRUE.
  else if (arg(1:2) == '-s') then
    LLsink=.TRUE.
  else if (arg(1:2) == '-u') then
    read(arg(3:),*,err=99,end=99) mxup_traj
  else if (arg(1:2) == '-P') then
    LL_internal_odb2ecma=.TRUE.
  else if (arg(1:2) == '-w') then
    read(arg(3:),*,err=99,end=99) iwtmethod
  else if (arg(1:2) == '-c') then          ! AF [31/10/2008] subwindows which means revmatchupdb would have to revert seqno / subseqno
    read(arg(3:),*,err=99,end=99) inumsubwin
  else if (arg(1:2) == '-n') then          ! AF [23/06/2011] numberof observations to average (iobs_averaged x iobs_averaged)
    read(arg(3:),*,err=99,end=99) iobs_averaged
  else if (arg(1:2) == '-t') then
    LLinit_odb_tables=.TRUE.
  else if (arg(1:2) == '-f') then
    LMONITOR_OBSTATFC = .TRUE.
    write(0,*) 'Shuffle LMONITOR_OBSTATFC is TRUE'
  else
    errflg = errflg + 1
  endif
  cycle
  99 continue
  errflg = errflg + 1
enddo

LLignore_timeslots = (numtsl < 0)

LLWTINDEP = (mod(iwtmethod,100) == 7) ! "7" stands for NSATEM number (hist.reasons)

LLfintraj_ECMA = (cfintraj=='ECMA') ! Final trajectory was performed with ECMA ?

L_swapout = .TRUE.
call codb_getenv('TO_ODB_SWAPOUT',env)
if (env /= ' ') L_swapout = (trim(env) == '1')
LLswapout = L_swapout

L_canari = .false.
call codb_getenv('TO_ODB_CANARI',env)
if (env /= ' ') L_canari = (trim(env) == '1')

L_reduc = .false.
call codb_getenv('TO_ODB_REDUC',env)
if (env /= ' ') L_reduc = (trim(env) == '1')

L_setactive = .false.
call codb_getenv('TO_ODB_SETACTIVE',env)
if (env /= ' ') L_setactive = (trim(env) == '1')

L_canalt = .false.
call codb_getenv('TO_ODB_CANALT',env)
if (env /= ' ') L_canalt = (trim(env) == '1')

LL_fulldb = .false.
call codb_getenv('TO_ODB_FULL',env)
if (env /= ' ') LL_fulldb = (trim(env) == '1')

LLscreen  = (inbase == 'ECMASCR' .and. outbase == 'ECMA')
LLminim   = (inbase == 'ECMA'    .and. outbase == 'CCMA')
if (LLminim .and. LLrevmatchup) LLminim = .FALSE. ! ... Just to make it clearer
LLmatchup = (inbase == 'CCMA'    .and. outbase == 'ECMA')
LLbufr2odb =(inbase == 'ECMA'    .and. outbase == 'ECMA'   ) .or. &
           &(inbase == 'ECMASCR' .and. outbase == 'ECMASCR') 

if (LECMWF) then
  if (LLbufr2odb) then
    if (numtsl < 0) errflg = errflg + 1   ! An attempt to run without -T option ?
  endif
endif

if (errflg > 0) then
  CALL abortdb('SHUFFLE','Usage: shuffle'//char(10)// &
   & ' -iinbase -oout_base -anprocA -bnprocB [-uMXUP_TRAJ]'//char(10)// &
   & ' -Bbasetime_in_YYYYMMDDHH -Lleft_margin -Rright_margin'//char(10)// &
   & ' -Tnumber_of_timeslots  (if < 0, then ignore timeslotting in certain processing)'//char(10)// &
   & ' -r(andomize_obs_distribution)'//char(10)// &
   & ' -M  (perform Mandalay-run flavour)'//char(10)// &
   & ' -m  (perform reverse-matchup)'//char(10)// &
   & ' -s  (matchup of sink-variables [atovs_pred] only)'//char(10)// &
   & ' -P(erform internal ECMA-file create)'//char(10)// &
   & ' -F[ECMA|CCMA] (final traj. was done with ECMA or CCMA)'//char(10)// &
   & ' -w <n> (weighting method; default <n>=107)'//char(10)// &
   & ' -t (init_odb_table is called)'//char(10)// &
   & ' -f (forecast diagnostic)'//char(10)// &
   & ' ',errflg) 
endif

if (myproc == 1) then
  log_io = 0
else
  log_io = 10
  open(log_io, file='/dev/null', status='unknown')
endif

iresupd = NRESUPD

if (mxup_traj > 0) then
  NRESUPD = MIN(mxup_traj,JPMXUP)
  if (myproc == 1) then
    write(log_io,*) 'No. of reserved updates (NRESUPD) temporarely set to ',NRESUPD
  endif
endif

if (myproc == 1) then
  write(log_io,*) 'inbase="'//trim(inbase)//'"'
  write(log_io,*) 'outbase="'//trim(outbase)//'"'
  write(log_io,*) 'No. of timeslots=',numtsl,', mxup_traj=',mxup_traj
  if (LLscreen .or. LLminim .or. LLmandalay) then
    write(log_io,*) 'nprocA, nprocB=',nproca,nprocb
    write(log_io,*) 'randomize obs=',LLWTREMAP
    write(log_io,*) 'ignore timeslots=',LLignore_timeslots
    write(log_io,*) 'weighting method=',iwtmethod
    write(log_io,'(1x,a,i8.8,2x,i6.6)') 'basedate, basetime=', basedate, basetime
    write(log_io,*) 'left and right margins=',lmargin,  rmargin
  else if (LLmatchup) then
    write(log_io,*) 'Final trajectory was performed with ECMA [True/False] ? ',&
     & LLfintraj_ECMA 
  endif
endif

LTOVSOH  = .TRUE.
LTOPASS  = .TRUE.
LTO1DVA  = .TRUE.
LTO1DSL  = .TRUE.
LTO1DUL  = .TRUE.
LTOBICO  = .TRUE.
LSSMIOH  = .TRUE.
LSSPASS  = .TRUE.
LSS1DVA  = .TRUE.
LSS1DSL  = .TRUE.
LSS1DUL  = .TRUE.
LATOVOH  = .TRUE.
LATPASS  = .TRUE.
LAT1DVA  = .TRUE.
LAT1DSL  = .TRUE.
LAT1DUL  = .TRUE.
LATBICO  = .TRUE.

call SUCMAF(+abs(MDIDB))

LLIFS = .FALSE. !*AF Standalone tool; not called from IFS ; to forbid call to grid_nearest in shuffle_odb (update_obsdb)
if (LLminim) then
  if (myproc == 1) then
    if (LL_fulldb) then
      write(log_io,*) '== *CMA reshuffle (i.e. ALL obs.)'
    else
      write(log_io,*) '== ECMA  ==> CCMA (i.e. only active obs.)'
    endif
  endif
  LLinputdb_writable = .TRUE.
  CALL SHUFFLE_ODB(log_io, inbase, outbase, LLinputdb_writable, LLswapout,&
   & basedate, basetime, mxup_traj, &
   & lmargin,  rmargin, &
   & numtsl, &
   & nproca, nprocb, &
   & iWTMETHOD, LLWTINDEP, LLWTREMAP, LLIFS, iobs_averaged, & 
   & force_all=LL_fulldb )
else if (LLmandalay) then
  if (myproc == 1) write(log_io,*) '== ECMASCR  ==> ECMA (all obs.; Mandalay-way)'
  info(1) = 0 ! The actual no. of pools upon return from OPENDB
  info(2) = mxup_traj ! The actual no. of $NMXUPD as seen by the database
  CALL OPENDB('ECMASCR', 'READONLY', info, 2)
  if (mxup_traj == -1 .OR. mxup_traj > info(2)) mxup_traj = info(2)
  if (myproc == 1) write(log_io,*) &
   & '== Mandalay execution: No. of pools upon input (ECMASCR) = ',info(1) 
  LLinputdb_writable = .FALSE.
  CALL SHUFFLE_ODB(log_io, inbase, outbase, LLinputdb_writable, LLswapout,&
   & basedate, basetime, mxup_traj, &
   & lmargin,  rmargin, &
   & numtsl, &
   & nproca, nprocb, &
   & iWTMETHOD, LLWTINDEP, LLWTREMAP, LLIFS, &
   & force_all=LL_fulldb)
  CALL setactivedb('ECMASCR')
  CALL CLOSEDB(.FALSE.)
else if (LLbufr2odb) then
  if (myproc == 1) write(log_io,*) '== ECMA  ==> ECMA (update all obs.)'
  LLinputdb_writable = .TRUE.
   info(1) = 0  ! The actual no. of pools upon return
  CALL OPENDB(inbase, 'OLD', info, 2)
  if (mxup_traj == -1) mxup_traj = info(2)

  CALL SHUFFLE_ODB(log_io, inbase, outbase, LLinputdb_writable, LLswapout,&
   & basedate, basetime, mxup_traj, &
   & lmargin,  rmargin, &
   & numtsl, &
   & nproca, nprocb, &
   & iWTMETHOD, LLWTINDEP, LLWTREMAP, LLIFS, &
   & force_all=LL_fulldb)
  
  if (LLinit_odb_tables) then
    call init_odb_tables
  endif
  CALL CLOSEDB(LLinputdb_writable)

else if (LLmatchup) then
  if (myproc == 1) then
    write(log_io,*) '== Matchup from CCMA ==> ECMA : LLsink = ',LLsink
    if (LL_internal_odb2ecma) &
     & write(log_io,*) '   Matchup follows internal ECMA-file create' 
  endif
  CALL matchupdb(numtsl, LLfintraj_ECMA, LL_internal_odb2ecma, LLsink, mxup_traj)
else if (LLrevmatchup) then
  if (myproc == 1) then
    write(log_io,*) '== Reverse matchup from ECMA ==> CCMA'
  endif
  CALL revmatchupdb(numtsl)
else
  CALL abortdb('SHUFFLE','Invalid input and/or output database(s)',-1)
endif

NRESUPD = iresupd
IF (LHOOK) CALL DR_HOOK('SHUFFLE',1,ZHOOK_HANDLE)

END SUBROUTINE SHUFFLE
